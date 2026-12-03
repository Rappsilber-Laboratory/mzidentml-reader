"""
converts mzIdentML files to DB entries
"""

import base64
import json
import logging
import ntpath
import os
import re
import struct
import traceback
from urllib.parse import unquote
from parser.APIWriter import APIWriter
from parser.compression import extract_gz, extract_zip_safe
from parser.paths import hide_paths
from parser.peaklistReader.PeakListWrapper import PeakListWrapper
from time import time
from typing import Any

import obonet
from lxml import etree
from pyteomics import (
    mzid,  # https://pyteomics.readthedocs.io/en/latest/data.html#controlled-vocabularies
)
from pyteomics.auxiliary import cvquery

# noinspection PyProtectedMember
from pyteomics.xml import _local_name
from sqlalchemy.exc import IntegrityError, SQLAlchemyError

_PSI_MS_OBO_URL = "https://raw.githubusercontent.com/HUPO-PSI/psi-ms-CV/master/psi-ms.obo"
_PSI_MS_OBO_LOCAL = os.path.join(os.path.dirname(__file__), "..", "obo", "psi-ms.obo")


class MzIdParseException(Exception):
    """Exception raised when parsing mzIdentML files."""

    pass


def _cvparam_accession(obj: Any, *, context: str) -> str:
    """Extract the cvParam accession from a pyteomics-parsed wrapper element.

    pyteomics represents a cvParam with no value= attribute as a cvstr
    carrying .accession, but a cvParam with a value= attribute as a
    {cvstr: unitstr} one-element dict where the key carries .accession.
    Both forms appear in real-world mzIdentML; this helper accepts either.

    Args:
        obj: The element pyteomics returned (e.g. sp_datum["FileFormat"]).
        context: Human-readable description of where this is being read,
            used in the error message so users can locate the offending
            element in their file.
    """
    if hasattr(obj, "accession"):
        return obj.accession
    if isinstance(obj, dict) and len(obj) == 1:
        key = next(iter(obj.keys()))
        if hasattr(key, "accession"):
            return key.accession
    raise MzIdParseException(
        f"Could not read cvParam accession for {context}. "
        f"Expected a single cvParam with an 'accession' attribute; got "
        f"{type(obj).__name__}: {obj!r}."
    )


# noinspection PyProtectedMember
class MzIdParser:
    """Class for parsing identification data from mzIdentML."""

    def __init__(
        self,
        mzid_path: str,
        peak_list_dir: str | None,
        writer: Any,
        logger: logging.Logger,
    ) -> None:
        """Initialise the Parser.

        Args:
            mzid_path: Path to mzidentML file
            peak_list_dir: Path to the directory containing the peak list file(s)
            writer: Result writer
            logger: Logger
        """
        self.search_modifications = None
        self.mzid_path = mzid_path

        self.peak_list_readers = (
            {}
        )  # peak list readers indexed by spectraData_ref
        self.spectra_data_id_lookup = (
            {}
        )  # spectra_data_ref to spectra_data_id lookup
        self.sip_ref_to_sip_id_lookup = {}  # sip_ref to sip_id lookup
        self.sil_ref_to_protocol_id_lookup = {}  # sip_ref to sip_id lookup
        self.pep_ref_to_pep_id_lookup = {}  # peptide_ref to peptide_id lookup
        self.dbseqs = {}

        self.peak_list_dir = peak_list_dir
        if peak_list_dir and not peak_list_dir.endswith("/"):
            self.peak_list_dir += "/"

        self.writer = writer
        self.logger = logger

        try:
            self.ms_obo = obonet.read_obo(_PSI_MS_OBO_URL)
        except Exception:
            self.logger.warning(
                "Could not fetch psi-ms.obo from network; using bundled fallback."
            )
            self.ms_obo = obonet.read_obo(_PSI_MS_OBO_LOCAL)

        self.contains_crosslinks = False
        self.is_de_novo = False

        self.warnings = set()

        if self.mzid_path.endswith(".gz") or self.mzid_path.endswith(".zip"):
            raise ValueError(
                f"MzIdParser requires a decompressed .mzid file; got: "
                f"{os.path.basename(self.mzid_path)}. "
                "Decompress with compression.extract_mzid_archive() before passing to MzIdParser."
            )

        self.write_new_upload()  # overridden (empty function) in xiSPEC subclass

        self.logger.info("reading mzid - start " + self.mzid_path)
        start_time = time()
        # schema:
        # https://raw.githubusercontent.com/HUPO-PSI/mzIdentML/master/schema/mzIdentML1.2.0.xsd
        try:
            self.mzid_reader = mzid.MzIdentML(
                self.mzid_path, retrieve_refs=False
            )
        except Exception as e:
            raise MzIdParseException(
                f"Could not read {os.path.basename(self.mzid_path)}: "
                f"{type(e).__name__}: {hide_paths(e, self.mzid_path, os.path.dirname(self.mzid_path))}"
            ) from e

        self.logger.info(
            "reading mzid - done. Time: {} sec".format(
                round(time() - start_time, 2)
            )
        )

    def parse(self) -> None:
        """Parse the file."""
        start_time = time()
        self.upload_info()  # overridden (empty function) in xiSPEC subclass
        self.parse_analysis_protocol_collection()
        self.parse_spectradata_and_init_peak_list_readers()
        self.parse_analysis_collection()
        self.parse_db_sequences()  # overridden (empty function) in xiSPEC subclass
        self.parse_peptides()
        self.parse_peptide_evidences()
        if not self.is_de_novo:
            self.check_target_proteins_have_sequence()
        self.main_loop()

        self.fill_in_missing_scores()  # empty here, overridden in xiSPEC subclass to do stuff
        self.write_other_info()  # overridden (empty function) in xiSPEC subclass

        # Log write summary for API method
        if hasattr(self.writer, 'get_write_summary'):
            summary = self.writer.get_write_summary()
            self.logger.info(f"write summary: {summary}")

        self.logger.info(
            "all done! Total time: "
            + str(round(time() - start_time, 2))
            + " sec"
        )

    @staticmethod
    def check_spectra_data_validity(sp_datum: dict[str, Any]) -> None:
        """Check if the SpectraData element is valid.

        Args:
            sp_datum: SpectraData element dictionary
        """
        # is there anything we'd like to complain about?
        # SpectrumIDFormat
        # if (
        #     "SpectrumIDFormat" not in sp_datum
        #     or sp_datum["SpectrumIDFormat"] is None
        # ):
        #     raise MzIdParseException("SpectraData is missing SpectrumIdFormat")
        # if not hasattr(sp_datum["SpectrumIDFormat"], "accession"):
        #     raise MzIdParseException(
        #         "SpectraData.SpectrumIdFormat is missing accession"
        #     )
        # if sp_datum["SpectrumIDFormat"].accession is None:
        #     raise MzIdParseException(
        #         "SpectraData.SpectrumIdFormat is missing accession"
        #     )
        #
        # # FileFormat
        # if "FileFormat" not in sp_datum or sp_datum["FileFormat"] is None:
        #     raise MzIdParseException("SpectraData is missing FileFormat")
        # if not hasattr(sp_datum["FileFormat"], "accession"):
        #     raise MzIdParseException(
        #         "SpectraData.FileFormat is missing accession"
        #     )
        # if sp_datum["FileFormat"].accession is None:
        #     raise MzIdParseException(
        #         "SpectraData.FileFormat is missing accession"
        #     )

        # location
        if "location" not in sp_datum or sp_datum["location"] is None:
            raise MzIdParseException("SpectraData is missing location")

    def parse_spectradata_and_init_peak_list_readers(self) -> None:
        """Sets self.peak_list_readers by looping through SpectraData elements.

        Sets up a dictionary with spectra_data_ref as key and associated
        peak_list_reader as value.
        """
        peak_list_readers = {}
        spectra_data = []
        spectra_data_id_lookup = {}
        sd_int_id = 0
        for spectra_data_id in self.mzid_reader._offset_index[
            "SpectraData"
        ].keys():
            sp_datum = self.mzid_reader.get_by_id(
                spectra_data_id, tag_id="SpectraData"
            )

            self.check_spectra_data_validity(sp_datum)

            # SpectraData/@location is typed xsd:anyURI, so percent-decode
            # before extracting the basename. ntpath handles both forward
            # and backslash separators so we still strip the directory off
            # of producer-emitted Windows paths.
            raw_location = sp_datum["location"]
            decoded_location = unquote(raw_location)
            peak_list_file_name = ntpath.basename(decoded_location)
            file_format = _cvparam_accession(
                sp_datum["FileFormat"],
                context=f"SpectraData[id={spectra_data_id}].FileFormat",
            )
            spectrum_id_format = _cvparam_accession(
                sp_datum["SpectrumIDFormat"],
                context=(
                    f"SpectraData[id={spectra_data_id}].SpectrumIDFormat"
                ),
            )

            if self.peak_list_dir:
                peak_list_file_path = os.path.join(self.peak_list_dir, peak_list_file_name)
                # noinspection PyBroadException
                try:
                    peak_list_reader = PeakListWrapper(
                        peak_list_file_path, file_format, spectrum_id_format
                    )
                # ToDo: gz/zip code parts could do with refactoring
                except Exception:
                    # try gz version
                    try:
                        peak_list_reader = PeakListWrapper(
                            extract_gz(peak_list_file_path + ".gz"),
                            file_format,
                            spectrum_id_format,
                        )
                    except IOError:
                        # look for missing peak lists in zip files
                        for file in os.listdir(self.peak_list_dir):
                            if file.endswith(".zip"):
                                zip_file = os.path.join(
                                    self.peak_list_dir, file
                                )
                                try:
                                    extract_zip_safe(zip_file, self.peak_list_dir)
                                except IOError:
                                    raise IOError()
                        try:
                            peak_list_reader = PeakListWrapper(
                                peak_list_file_path,
                                file_format,
                                spectrum_id_format,
                            )
                        except Exception:
                            raise MzIdParseException(
                                f"Could not load peak list "
                                f"'{peak_list_file_name}' for "
                                f"SpectraData[id={spectra_data_id}]. "
                                f"Also tried .gz and any .zip archives. "
                                f"The mzid declares location="
                                f"{raw_location!r}; we use the basename "
                                f"{peak_list_file_name!r} (after URI "
                                f"percent-decoding) and expect the peak "
                                f"list file to be present alongside the "
                                f"mzid."
                            )

                peak_list_readers[spectra_data_id] = peak_list_reader

            spectra_datum = {
                "id": sd_int_id,
                "upload_id": self.writer.upload_id,
                # 'spectra_data_ref': spectra_data_id,
                "location": sp_datum["location"],
                "name": sp_datum.get("name", None),
                "external_format_documentation": sp_datum.get(
                    "externalFormatDocumentation", None
                ),
                "file_format": file_format,
                "spectrum_id_format": spectrum_id_format,
            }

            spectra_data.append(spectra_datum)
            spectra_data_id_lookup[spectra_data_id] = sd_int_id
            sd_int_id += 1

        self.writer.write_data("spectradata", spectra_data)

        self.peak_list_readers = peak_list_readers
        self.spectra_data_id_lookup = spectra_data_id_lookup

    def parse_analysis_protocol_collection(self) -> None:
        """Parse the AnalysisProtocolCollection and write SpectrumIdentificationProtocols."""
        self.logger.info("parsing AnalysisProtocolCollection- start")
        start_time = time()

        sid_protocols = []
        search_modifications = []
        enzymes = []
        sip_int_id = 0
        for sid_protocol_id in self.mzid_reader._offset_index[
            "SpectrumIdentificationProtocol"
        ].keys():
            try:
                sid_protocol = self.mzid_reader.get_by_id(
                    sid_protocol_id, detailed=True
                )
            except KeyError:
                raise MzIdParseException(
                    "SpectrumIdentificationProtocol not found: %s, "
                    "this can be caused by any schema error, "
                    "such as missing name or accession in a cvParam "
                    % sid_protocol_id
                )

            # FragmentTolerance
            try:
                frag_tol = sid_protocol["FragmentTolerance"]
                frag_tol_plus = frag_tol["search tolerance plus value"]
                frag_tol_value = re.sub("[^0-9,.]", "", str(frag_tol_plus))
                if not frag_tol_value:
                    # FragmentTolerance is present but its cvParam has no
                    # value= attribute. The producer asserted a tolerance
                    # without supplying a number; that's malformed input,
                    # not a missing-tolerance case, so fail loudly rather
                    # than silently substituting a default.
                    raise MzIdParseException(
                        "FragmentTolerance cvParam 'search tolerance plus "
                        "value' (MS:1001412) has no value attribute. "
                        "Include a numeric value."
                    )
                if frag_tol_plus.unit_info.lower() == "parts per million":
                    frag_tol_unit = "ppm"
                elif frag_tol_plus.unit_info.lower() == "dalton":
                    frag_tol_unit = "Da"
                else:
                    frag_tol_unit = frag_tol_plus.unit_info

                if not all(
                    [
                        frag_tol["search tolerance plus value"]
                        == frag_tol["search tolerance minus value"],
                        frag_tol["search tolerance plus value"].unit_info
                        == frag_tol["search tolerance minus value"].unit_info,
                    ]
                ):
                    raise MzIdParseException(
                        "Different values for search tolerance plus value"
                        "and minus value are not yet supported."
                    )

            except KeyError:
                self.warnings.add(
                    "could not parse ms2tolerance. Falling back to default: 10 ppm."
                )
                frag_tol_value = "10"
                frag_tol_unit = "ppm"

            try:
                analysis_software = self.mzid_reader.get_by_id(
                    sid_protocol["analysisSoftware_ref"]
                )
            except KeyError:
                analysis_software = None
                self.warnings.add(
                    f"No analysis software given for SpectrumIdentificationProtocol {sid_protocol}."
                )

            # Additional search parameters
            add_sp = sid_protocol.get("AdditionalSearchParams", {})
            # Threshold
            threshold = sid_protocol.get("Threshold", {})
            search_type = sid_protocol["SearchType"]
            if cvquery(search_type, "MS:1001010") is not None:
                self.is_de_novo = True
            data = {
                "id": sip_int_id,
                "upload_id": self.writer.upload_id,
                "sip_ref": sid_protocol["id"],
                "search_type": search_type,
                "frag_tol": frag_tol_value,
                "frag_tol_unit": frag_tol_unit,
                "additional_search_params": cvquery(add_sp),
                "analysis_software": analysis_software,
                "threshold": threshold,
            }

            # Modifications
            if "ModificationParams" in sid_protocol:
                mod_index = 0
                for mod in sid_protocol["ModificationParams"][
                    "SearchModification"
                ]:
                    accessions = cvquery(mod)
                    crosslinker_id = cvquery(mod, "MS:1002509")
                    if crosslinker_id is None:
                        crosslinker_id = cvquery(mod, "MS:1002510")
                    if (
                        crosslinker_id
                    ):  # it's a string but don't want to convert null to word 'None'
                        crosslinker_id = str(crosslinker_id)

                    mass_delta = mod["massDelta"]
                    if mass_delta == float("inf") or mass_delta == float(
                        "-inf"
                    ):
                        mass_delta = None
                        self.warnings.add(
                            "SearchModification with massDelta of +/- infinity found."
                        )

                    search_modifications.append(
                        {
                            "id": mod_index,
                            "upload_id": self.writer.upload_id,
                            "protocol_id": sid_protocol["id"],
                            "mass": mass_delta,
                            "residues": "".join(
                                [r for r in mod["residues"] if r != " "]
                            ),
                            "fixed_mod": mod["fixedMod"],
                            "accessions": accessions,
                            "crosslinker_id": crosslinker_id,
                        }
                    )
                    mod_index += 1

            # Enzymes
            if "Enzymes" in sid_protocol:
                for enzyme in sid_protocol["Enzymes"]["Enzyme"]:

                    enzyme_name = None
                    enzyme_accession = None

                    # optional child element SiteRegexp
                    site_regexp = enzyme.get("SiteRegexp", None)

                    # optional child element EnzymeName
                    try:
                        enzyme_name_el = enzyme["EnzymeName"]
                        # get cvParams that are children of 'cleavage agent name' (MS:1001045)
                        # there is a mandatory UserParam subelement of EnzymeName which we are ignoring
                        enzyme_name = self.get_cv_params(
                            enzyme_name_el, "MS:1001045"
                        )
                        if len(enzyme_name) > 1:
                            # Some producers add the "unspecific cleavage" /
                            # "no cleavage" flag cvParams alongside the real
                            # enzyme name. Both are is_a children of
                            # MS:1001045 in PSI-MS, but only real enzymes
                            # have a has_regexp edge in the OBO. Use that
                            # to disambiguate.
                            with_regexp = {
                                k: v
                                for k, v in enzyme_name.items()
                                if any(
                                    key == "has_regexp"
                                    for _, _, key in self.ms_obo.out_edges(
                                        k.accession, keys=True
                                    )
                                )
                            }
                            if len(with_regexp) == 1:
                                enzyme_name = with_regexp
                        if len(enzyme_name) > 1:
                            raise MzIdParseException(
                                f"Error when parsing EnzymeName from Enzyme:\n{json.dumps(enzyme)}"
                            )
                        enzyme_name_cv = list(enzyme_name.keys())[0]
                        enzyme_name = enzyme_name_cv
                        enzyme_accession = enzyme_name_cv.accession
                        # if the site_regexp was missing look it up using obo
                        if site_regexp is None:
                            for child, parent, key in self.ms_obo.out_edges(
                                enzyme_accession, keys=True
                            ):
                                if key == "has_regexp":
                                    site_regexp = self.ms_obo.nodes[parent][
                                        "name"
                                    ]
                    # fallback if no EnzymeName
                    except KeyError:
                        try:
                            # optional potentially ambiguous common name
                            enzyme_name = enzyme["name"]
                        except KeyError:
                            # no name attribute
                            pass

                    enzymes.append(
                        {
                            "id": enzyme["id"],
                            "upload_id": self.writer.upload_id,
                            "protocol_id": sid_protocol["id"],
                            "name": enzyme_name,
                            "c_term_gain": enzyme.get("cTermGain", None),
                            "n_term_gain": enzyme.get("nTermGain", None),
                            "min_distance": enzyme.get("minDistance", None),
                            "missed_cleavages": enzyme.get(
                                "missedCleavages", None
                            ),
                            "semi_specific": enzyme.get("semiSpecific", None),
                            "site_regexp": site_regexp,
                            "accession": enzyme_accession,
                        }
                    )

            sid_protocols.append(data)
            self.sip_ref_to_sip_id_lookup[sid_protocol["id"]] = sip_int_id
            sip_int_id += 1

        self.mzid_reader.reset()
        self.logger.info(
            "parsing AnalysisProtocolCollection - done. Time: {} sec".format(
                round(time() - start_time, 2)
            )
        )

        self.writer.write_data("spectrumidentificationprotocol", sid_protocols)
        if search_modifications:
            self.writer.write_data("searchmodification", search_modifications)
        if enzymes:
            self.writer.write_data("enzyme", enzymes)

    def parse_analysis_collection(self):
        """Parse the AnalysisCollection element of the mzIdentML file."""
        self.logger.info("parsing AnalysisCollection - start")
        start_time = time()
        spectrum_identification = []
        for si_key in self.mzid_reader._offset_index[
            "SpectrumIdentification"
        ].keys():
            si = self.mzid_reader.get_by_id(si_key, detailed=True)
            spectra_data_refs = []
            for input_spectra in si["InputSpectra"]:
                spectra_data_refs.append(input_spectra["spectraData_ref"])
            search_database_refs = []
            for search_database_ref in si["SearchDatabaseRef"]:
                search_database_refs.append(
                    search_database_ref["searchDatabase_ref"]
                )
            si_data = {
                "upload_id": self.writer.upload_id,
                "spectrum_identification_protocol_ref": si[
                    "spectrumIdentificationProtocol_ref"
                ],
                "spectrum_identification_list_ref": si[
                    "spectrumIdentificationList_ref"
                ],
                "spectrum_identification_id": si_key,
                "spectra_data_refs": spectra_data_refs,
                "search_database_refs": search_database_refs,
            }
            spectrum_identification.append(si_data)
            self.sil_ref_to_protocol_id_lookup[
                si["spectrumIdentificationList_ref"]
            ] = self.sip_ref_to_sip_id_lookup[
                si["spectrumIdentificationProtocol_ref"]
            ]
        self.mzid_reader.reset()
        self.logger.info(
            "parsing AnalysisCollection - done. Time: {} sec".format(
                round(time() - start_time, 2)
            )
        )

        self.writer.write_data(
            "analysiscollectionspectrumidentification", spectrum_identification
        )

    def parse_db_sequences(self):
        """Parse and write the DBSequences."""
        self.logger.info("parse db sequences - start")
        start_time = time()

        db_sequences = []
        db_seq_index = 0
        for db_id in self.mzid_reader._offset_index["DBSequence"].keys():
            db_sequence = self.mzid_reader.get_by_id(
                db_id, tag_id="DBSequence"
            )
            db_sequence_data = {
                "id": db_id,
                "accession": db_sequence["accession"],
                "upload_id": self.writer.upload_id,
            }

            # name, optional elem att
            if "name" in db_sequence:
                db_sequence_data["name"] = db_sequence["name"]
            else:
                db_sequence_data["name"] = db_sequence["accession"]

            # description
            try:
                # get the key by checking for the protein description accession number
                db_sequence_data["description"] = cvquery(
                    db_sequence, "MS:1001088"
                )
            except ValueError:
                db_sequence_data["description"] = None

            # Seq is optional child elem of DBSequence
            if "Seq" in db_sequence and isinstance(db_sequence["Seq"], str):
                db_sequence_data["sequence"] = db_sequence["Seq"]
            elif "length" in db_sequence:
                db_sequence_data["sequence"] = "X" * db_sequence["length"]

            db_sequences.append(db_sequence_data)
            self.dbseqs[db_id] = db_sequence_data

            # Batch write 500 db sequences
            db_seq_index += 1
            if db_seq_index % 500 == 0:
                self.logger.debug("writing 500 db sequences to DB")
                self.writer.write_data("dbsequence", db_sequences)
                db_sequences = []

        if not self.dbseqs:
            if not self.is_de_novo:
                raise MzIdParseException(
                    "No DBSequence elements found. A non-de-novo search must reference a protein "
                    "database. If this is a de novo search, add the cvParam MS:1001010 "
                    "('de novo search') to the SearchType in your SpectrumIdentificationProtocol."
                )
        elif db_sequences:
            self.writer.write_data("dbsequence", db_sequences)

        self.logger.info(
            "parse db sequences - done. Time: {} sec".format(
                round(time() - start_time, 2)
            )
        )

    def parse_peptides(self):
        """Parse and write the peptides."""
        start_time = time()
        self.logger.info("parse peptides - start")

        peptide_index = 0
        peptides = []
        for pep_id in self.mzid_reader._offset_index["Peptide"].keys():
            peptide = self.mzid_reader.get_by_id(pep_id, tag_id="Peptide")
            link_site_donor = None
            link_site_acc = None
            crosslinker_modmass = 0
            crosslinker_pair_id_donor = None
            crosslinker_pair_id_acceptor = None
            mod_pos = []
            mod_accessions = []
            mod_avg_masses = []
            mod_monoiso_masses = []
            # if someone tried to record higher order crosslinks (multiple donors/acceptors) it would break this
            if "Modification" in peptide.keys():
                # parse modifications and crosslink info
                for mod in peptide["Modification"]:
                    # crosslink donor
                    temp = cvquery(mod, "MS:1002509")
                    if temp is not None:
                        crosslinker_pair_id_donor = temp
                        link_site_donor = mod["location"]
                        crosslinker_modmass = mod["monoisotopicMassDelta"]
                    # crosslink acceptor/
                    else:
                        temp = cvquery(mod, "MS:1002510")
                        if temp is not None:
                            crosslinker_pair_id_acceptor = temp
                            link_site_acc = mod["location"]

                    # for all modifications
                    cvs = cvquery(mod)
                    mod_pos.append(mod["location"])
                    mod_accessions.append(
                        cvs
                    )  # unit of fragment loss is always daltons
                    mod_avg_masses.append(mod.get("avgMassDelta", None))
                    mod_monoiso_masses.append(
                        mod.get("monoisotopicMassDelta", None)
                    )

            crosslinker_pair_id = None
            link_site1 = None
            link_site2 = None
            if (
                crosslinker_pair_id_donor is not None
                and crosslinker_pair_id_acceptor is None
            ):
                # crosslink donor
                link_site1 = link_site_donor
                link_site2 = None
                crosslinker_pair_id = crosslinker_pair_id_donor
            elif (
                crosslinker_pair_id_donor is None
                and crosslinker_pair_id_acceptor is not None
            ):
                # crosslink acceptor
                link_site1 = link_site_acc
                link_site2 = None
                crosslinker_pair_id = crosslinker_pair_id_acceptor
            elif (
                crosslinker_pair_id_donor is not None
                and crosslinker_pair_id_acceptor is not None
            ):
                if crosslinker_pair_id_donor == crosslinker_pair_id_acceptor:
                    # loop link
                    link_site1 = link_site_donor
                    link_site2 = link_site_acc
                    crosslinker_pair_id = crosslinker_pair_id_donor
                else:
                    raise MzIdParseException(
                        f"Crosslinker pair ids do not match for peptide {pep_id}, higher order "
                        f"crosslinks, including multiple looplinks in peptide not supported"
                    )

            # link site validity check
            if link_site1 is not None and link_site1 < 0:
                raise MzIdParseException(
                    f"Link site for peptide {pep_id} is negative"
                )
            if link_site2 is not None and link_site2 < 0:
                raise MzIdParseException(
                    f"Link site for peptide {pep_id} is negative"
                )

            peptide_data = {
                "id": peptide_index,
                # 'ref': peptide['id'],
                "upload_id": self.writer.upload_id,
                "base_sequence": peptide["PeptideSequence"],
                "mod_accessions": mod_accessions,
                "mod_positions": mod_pos,
                "mod_avg_mass_deltas": mod_avg_masses,
                "mod_monoiso_mass_deltas": mod_monoiso_masses,
                "link_site1": link_site1,
                "link_site2": link_site2,
                "crosslinker_modmass": crosslinker_modmass,
                "crosslinker_pair_id": crosslinker_pair_id,
            }

            peptides.append(peptide_data)
            self.pep_ref_to_pep_id_lookup[peptide["id"]] = peptide_index

            # Batch write 500 peptides into the DB
            if peptide_index > 0 and peptide_index % 500 == 0:
                self.logger.debug("writing 500 peptides to DB")
                try:
                    self.writer.write_data("modifiedpeptide", peptides)
                    peptides = []
                except Exception as e:
                    raise e
            peptide_index += 1

        # write the remaining peptides
        try:
            self.writer.write_data("modifiedpeptide", peptides)
        except Exception as e:
            raise e

        self.logger.info(
            f"parse peptides - done. Time: {round(time() - start_time, 2)} sec"
        )

    def parse_peptide_evidences(self):
        """Parse and write the peptide evidences."""
        start_time = time()
        self.logger.info("parse peptide evidences - start")

        for db_seq in self.dbseqs.values():
            db_seq["is_decoy"] = False

        pep_evidences = []
        for pep_ev_id in self.mzid_reader._offset_index[
            "PeptideEvidence"
        ].keys():
            peptide_evidence = self.mzid_reader.get_by_id(
                pep_ev_id, tag_id="PeptideEvidence", retrieve_refs=False
            )

            pep_start = -1
            if "start" in peptide_evidence:
                pep_start = peptide_evidence["start"]  # start att, optional

            is_decoy = False
            if "isDecoy" in peptide_evidence:
                is_decoy = peptide_evidence["isDecoy"]  # isDecoy att, optional
                if is_decoy:
                    self.dbseqs[peptide_evidence["dBSequence_ref"]][
                        "is_decoy"
                    ] = True

            pep_ev_data = {
                "upload_id": self.writer.upload_id,
                "peptide_id": self.pep_ref_to_pep_id_lookup[
                    peptide_evidence["peptide_ref"]
                ],
                "dbsequence_id": peptide_evidence["dBSequence_ref"],
                # 'protein_accession': seq_id_to_acc_map[peptide_evidence["dBSequence_ref"]],
                "pep_start": pep_start,
                "is_decoy": is_decoy,
            }

            pep_evidences.append(pep_ev_data)

            # Batch write 500 peptide evidences into the DB
            if len(pep_evidences) % 500 == 0:
                self.logger.debug("writing 500 peptide_evidences to DB")
                try:
                    self.writer.write_data("peptideevidence", pep_evidences)
                    pep_evidences = []
                except IntegrityError as e:
                    self._raise_for_pe_unique_violation(e, pep_evidences)
                    raise

        # write the remaining data
        if not self.mzid_reader._offset_index["PeptideEvidence"]:
            if not self.is_de_novo:
                raise MzIdParseException(
                    "No PeptideEvidence elements found. A non-de-novo search must link peptides "
                    "to proteins via PeptideEvidence. If this is a de novo search, add the cvParam "
                    "MS:1001010 ('de novo search') to the SearchType in your "
                    "SpectrumIdentificationProtocol."
                )
        elif pep_evidences:
            try:
                self.writer.write_data("peptideevidence", pep_evidences)
            except IntegrityError as e:
                self._raise_for_pe_unique_violation(e, pep_evidences)
                raise

        self.mzid_reader.reset()

        self.logger.info(
            "parse peptide evidences - done. Time: {} sec".format(
                round(time() - start_time, 2)
            )
        )

    def _raise_for_pe_unique_violation(
        self, err: IntegrityError, batch: list[dict[str, Any]]
    ) -> None:
        """If `err` is a mzIdentML §6.49 PE uniqueness violation, raise a clear exception.

        The DB enforces one row per (upload_id, peptide_id, dbsequence_id,
        pep_start) — the §6.49 invariant. To identify the offending triple we
        try, in order:
          1. PG's diag.message_detail (zero extra DB work — Postgres path).
          2. The failing batch itself, for an in-batch duplicate.
          3. A single SELECT against the table to find which row in the batch
             was already committed by a previous batch (cross-batch case for
             backends without rich error diagnostics, e.g. SQLite).

        No-op if `err` isn't the PE uniqueness violation.
        """
        orig = getattr(err, "orig", None)
        diag = getattr(orig, "diag", None)
        is_pg_pe = (
            diag is not None
            and getattr(diag, "constraint_name", None) == "peptideevidence_pkey"
        )
        orig_text = str(orig) if orig is not None else ""
        is_other_pe = (
            "UNIQUE constraint failed" in orig_text
            and "peptideevidence" in orig_text
        )
        if not (is_pg_pe or is_other_pe):
            return

        reverse = {v: k for k, v in self.pep_ref_to_pep_id_lookup.items()}
        peptide_id: Any = None
        dbseq: Any = None
        pep_start: Any = None

        # 1. Postgres diag.
        if is_pg_pe:
            match = re.search(
                r"\(upload_id, peptide_id, dbsequence_id, pep_start\)="
                r"\(([^,]+), ([^,]+), (.+), ([^)]+)\) already exists",
                getattr(diag, "message_detail", "") or "",
            )
            if match is not None:
                _, pid, dbseq, pep_start = match.groups()
                peptide_id = int(pid)

        # 2. In-batch scan.
        if peptide_id is None and batch:
            seen: dict[tuple[Any, Any, Any], int] = {}
            for row in batch:
                key = (row["peptide_id"], row["dbsequence_id"], row["pep_start"])
                if key in seen:
                    peptide_id, dbseq, pep_start = key
                    break
                seen[key] = 1

        # 3. Cross-batch SELECT.
        if peptide_id is None and batch and hasattr(self.writer, "engine"):
            from sqlalchemy import MetaData, Table, select, tuple_

            try:
                table = Table(
                    "peptideevidence",
                    MetaData(),
                    autoload_with=self.writer.engine,
                )
                triples = [
                    (r["peptide_id"], r["dbsequence_id"], r["pep_start"])
                    for r in batch
                ]
                stmt = select(
                    table.c.peptide_id, table.c.dbsequence_id, table.c.pep_start
                ).where(
                    table.c.upload_id == self.writer.upload_id,
                    tuple_(
                        table.c.peptide_id,
                        table.c.dbsequence_id,
                        table.c.pep_start,
                    ).in_(triples),
                )
                with self.writer.engine.connect() as conn:
                    hit = conn.execute(stmt).first()
                if hit is not None:
                    peptide_id, dbseq, pep_start = hit
            except Exception:
                pass  # fall through to generic message

        prefix = (
            "Duplicate <PeptideEvidence> entries violate mzIdentML 1.2 §6.49 "
            "(\"there MUST only be one PeptideEvidence item per "
            "Peptide-to-DBSequence-position\").\n"
        )
        suffix = (
            "\nThe mzIdentML producer must emit a single <PeptideEvidence> per "
            "(peptide_ref, dBSequence_ref, start) triple and have every "
            "<PeptideEvidenceRef> reuse that single @id."
        )

        mzid_name = os.path.basename(self.mzid_path)
        if peptide_id is None:
            raise MzIdParseException(
                f"{prefix}File:  {mzid_name}{suffix}"
            ) from err

        peptide_ref = reverse.get(peptide_id, f"<internal id {peptide_id}>")
        raise MzIdParseException(
            f"{prefix}"
            f"File:           {mzid_name}\n"
            f"Duplicate key:  peptide_ref={peptide_ref}, "
            f"dBSequence_ref={dbseq}, start={pep_start}\n\n"
            "To locate the offending rows, run:\n"
            f"  grep -n 'peptide_ref=\"{peptide_ref}\".*"
            f"dBSequence_ref=\"{dbseq}\".*start=\"{pep_start}\"' \\\n"
            f"    {mzid_name}"
            f"{suffix}"
        ) from err

    def check_target_proteins_have_sequence(self):
        """Check that all target proteins have a sequence."""

        for db_seq in self.dbseqs.values():
            if not db_seq.get("sequence") and not db_seq["is_decoy"]:
                raise MzIdParseException(
                    f"DBSequence {db_seq['accession']} has no sequence."
                )

    def main_loop(self):
        """Parse the <SpectrumIdentificationResult>s and <SpectrumIdentificationItem>s within."""
        main_loop_start_time = time()
        self.logger.info("main loop - start")

        msi_regex = re.compile(r"^([0-9]+)(?::(P|C))$")

        spec_count = 0
        spectra = []
        spectrum_identifications = []

        # iterate over all the spectrum identification lists
        for sil_id in self.mzid_reader._offset_index[
            "SpectrumIdentificationList"
        ].keys():
            # sil = self.mzid_reader.get_by_id(sil_id, tag_id='SpectrumIdentificationList')
            self.mzid_reader.reset()
            for sid_result in iterfind_when(
                self.mzid_reader,
                "SpectrumIdentificationResult",
                "SpectrumIdentificationList",
                lambda x: x.attrib["id"] == sil_id,
                retrieve_refs=False,
            ):
                if self.peak_list_dir:
                    peak_list_reader = self.peak_list_readers[
                        sid_result["spectraData_ref"]
                    ]

                    spectrum = peak_list_reader[sid_result["spectrumID"]]

                    # DatabaseWriter stores the numpy arrays as whatever the spectrum
                    # columns are (float8[]/real[] in PostgreSQL, packed float64 blobs in
                    # SQLite or older bytea schemas).
                    mz_blob = spectrum.mz_values
                    intensity_blob = spectrum.int_values
                    # The API takes tightly packed float64 binary, base64 encoded
                    if isinstance(self.writer, APIWriter):
                        mz_blob = mz_blob.tolist()
                        mz_blob = struct.pack(f"{len(mz_blob)}d", *mz_blob)
                        intensity_blob = intensity_blob.tolist()
                        intensity_blob = struct.pack(
                            f"{len(intensity_blob)}d", *intensity_blob
                        )
                        mz_blob = base64.b64encode(mz_blob).decode("utf-8")
                        intensity_blob = base64.b64encode(
                            intensity_blob
                        ).decode("utf-8")

                    spectra.append(
                        {
                            "id": sid_result["spectrumID"],
                            "spectra_data_id": self.spectra_data_id_lookup[
                                sid_result["spectraData_ref"]
                            ],
                            "upload_id": self.writer.upload_id,
                            "peak_list_file_name": ntpath.basename(
                                peak_list_reader.peak_list_path
                            ),
                            "precursor_mz": spectrum.precursor["mz"],
                            "precursor_charge": spectrum.precursor["charge"],
                            "mz": mz_blob,
                            "intensity": intensity_blob,
                            "retention_time": spectrum.rt,
                        }
                    )

                crosslink_ident_dict = dict()
                noncov_ident_dict = dict()
                linear_ident_dict = dict()
                linear_index = -1  # negative index values for linear peptides

                for spec_id_item in sid_result["SpectrumIdentificationItem"]:
                    cvs = cvquery(spec_id_item)
                    # local_ident_id is the value of crosslink spectrum identifentification item,
                    # of noncov. assoc. sii or of id made up for linear
                    if "MS:1002511" in cvs:
                        self.contains_crosslinks = True
                        local_ident_id = cvs["MS:1002511"]
                        ident_dict = crosslink_ident_dict
                    elif "MS:1003331" in cvs:
                        local_ident_id = cvs["MS:1003331"]
                        ident_dict = noncov_ident_dict
                    else:  # assuming linear
                        local_ident_id = linear_index
                        linear_index -= 1
                        ident_dict = linear_ident_dict

                    # check if seen it before
                    if local_ident_id in ident_dict.keys():
                        # do crosslink specific stuff
                        ident_data = ident_dict.get(local_ident_id)
                        ident_data["pep2_id"] = self.pep_ref_to_pep_id_lookup[
                            spec_id_item["peptide_ref"]
                        ]
                    else:
                        # do stuff common to linears and crosslinks

                        psm_level_stats = self.get_cv_params(
                            spec_id_item, "MS:1001143"
                        )  # 'MS:1002347')

                        rank = spec_id_item["rank"]
                        # from mzidentML schema 1.2.0: For PMF data, the rank attribute may be
                        # meaningless and values of rank = 0 should be given.
                        # xiSPEC front-end expects rank = 1 as default
                        if rank is None or int(rank) == 0:
                            rank = 1

                        calculated_mass_to_charge = None
                        if "calculatedMassToCharge" in spec_id_item.keys():
                            calculated_mass_to_charge = float(
                                spec_id_item["calculatedMassToCharge"]
                            )

                        msi_id = None
                        msi_pc = None
                        if "MS:1003332" in cvs:
                            msi = cvs["MS:1003332"]
                            m = msi_regex.match(msi)
                            msi_id = m[1]
                            msi_pc = m[2]

                        sd_int_id = self.spectra_data_id_lookup[
                            sid_result["spectraData_ref"]
                        ]
                        ident_data = {
                            "id": spec_id_item["id"],
                            "upload_id": self.writer.upload_id,
                            "spectrum_id": sid_result["spectrumID"],
                            "spectra_data_id": sd_int_id,
                            "pep1_id": self.pep_ref_to_pep_id_lookup[
                                spec_id_item["peptide_ref"]
                            ],
                            "pep2_id": None,
                            "charge_state": int(spec_id_item["chargeState"]),
                            "pass_threshold": spec_id_item["passThreshold"],
                            "rank": int(rank),
                            "scores": psm_level_stats,
                            "exp_mz": spec_id_item["experimentalMassToCharge"],
                            "calc_mz": calculated_mass_to_charge,
                            "sip_id": self.sil_ref_to_protocol_id_lookup[
                                sil_id
                            ],
                            "multiple_spectra_identification_id": msi_id,
                            "multiple_spectra_identification_pc": msi_pc,
                        }

                        ident_dict[local_ident_id] = ident_data

                spectrum_identifications += linear_ident_dict.values()
                spectrum_identifications += crosslink_ident_dict.values()
                spectrum_identifications += noncov_ident_dict.values()
                spec_count += 1

                if spec_count % 500 == 0:
                    self.logger.debug(
                        "writing 500 entries (500 spectra and their idents) to DB"
                    )
                    if self.peak_list_dir:
                        self.writer.write_data("spectrum", spectra)
                    spectra = []
                    self.writer.write_data(
                        "match", spectrum_identifications
                    )
                    spectrum_identifications = []

        # end main loop
        self.logger.info(
            "main loop - done Time: {} sec".format(
                round(time() - main_loop_start_time, 2)
            )
        )

        # once loop is done write remaining data to DB
        db_wrap_up_start_time = time()
        self.logger.info("write remaining entries to DB - start")

        if self.peak_list_dir and spectra:  # spectra is not empty
            self.writer.write_data("spectrum", spectra)
        if spectrum_identifications:  # spectrum_identifications is not empty
            self.writer.write_data("match", spectrum_identifications)

        self.logger.info(
            "write remaining entries to DB - done.  Time: {} sec".format(
                round(time() - db_wrap_up_start_time, 2)
            )
        )

    # noinspection PyBroadException
    def upload_info(self):
        """write mzid file level info to the DB."""
        upload_info_start_time = time()
        self.logger.info("parse upload info - start")
        self.mzid_reader.reset()
        # Analysis Software List - optional element
        # noinspection PyBroadException
        try:
            analysis_software_list = self.mzid_reader.iterfind(
                "AnalysisSoftwareList"
            ).next()
        except Exception:
            analysis_software_list = {}

        spectra_formats = []
        for spectra_data_id in self.mzid_reader._offset_index[
            "SpectraData"
        ].keys():
            sp_datum = self.mzid_reader.get_by_id(
                spectra_data_id, tag_id="SpectraData", detailed=True
            )
            spectra_formats.append(sp_datum)

        # Provider - optional element
        try:
            provider = self.mzid_reader.iterfind("Provider").next()
        except Exception:
            provider = {}
        self.mzid_reader.reset()

        # AuditCollection - optional element
        try:
            audits = self.mzid_reader.iterfind("AuditCollection").next()
        except Exception:
            audits = {}
        self.mzid_reader.reset()

        # AnalysisSampleCollection - optional element
        try:
            samples = self.mzid_reader.iterfind(
                "AnalysisSampleCollection"
            ).next()["Sample"]
        except Exception:
            samples = {}
        self.mzid_reader.reset()

        # BibliographicReference - optional element
        bib_refs = []
        for bib in self.mzid_reader.iterfind("BibliographicReference"):
            bib_refs.append(bib)
        self.mzid_reader.reset()

        self.writer.write_mzid_info(
            analysis_software_list,
            spectra_formats,
            provider,
            audits,
            samples,
            bib_refs,
            self.writer.upload_id,
        )

        self.logger.info(
            "getting upload info - done  Time: {} sec".format(
                round(time() - upload_info_start_time, 2)
            )
        )

    def fill_in_missing_scores(self):
        """Legacy xiSPEC, ignore."""
        pass

    def write_new_upload(self):
        """Write new upload."""
        filename = os.path.basename(self.mzid_path)
        upload_data = {
            "identification_file_name": filename,
            "project_id": self.writer.pxid,
            "identification_file_name_clean": re.sub(
                r"[^0-9a-zA-Z-]+", "-", filename
            ),
        }
        table = "upload"

        response = self.writer.write_new_upload(table, upload_data)
        if response is not None:
            # APIWriter returns response.json() which may be a dict (e.g. {"id": 5})
            # DatabaseWriter returns a raw int from RETURNING clause
            if isinstance(response, dict):
                upload_id = response.get("id") or response.get("upload_id")
                if upload_id is None:
                    raise Exception(
                        f"API response dict does not contain 'id' or 'upload_id': {response}"
                    )
                self.writer.upload_id = int(upload_id)
            else:
                self.writer.upload_id = int(response)
        else:
            raise Exception(
                "Response is not available to create a upload ID"
            )

    def write_other_info(self):
        """Write remaining information into Upload table."""
        self.writer.write_other_info(
            self.contains_crosslinks,
            list(self.warnings),
            self.writer.upload_id,
        )

    @staticmethod
    def get_accessions(element):
        """Get the cvParam accessions for the given element. BUT ALSO INCLUDE EMPTY STRING FOR NON CV PARAMS."""
        accessions = []
        for el in element.keys():
            if hasattr(el, "accession"):
                accessions.append(el.accession)
            else:
                accessions.append("")
        return accessions

    def get_cv_params(self, element, super_cls_accession=None):
        """Get the cvParams of an element.

        Args:
            element: Element dictionary from MzIdParser (pyteomics)
            super_cls_accession: Accession number of the superclass

        Returns:
            Filtered dictionary of cvParams
        """
        accessions = self.get_accessions(element)

        if super_cls_accession is None:
            filtered_idx = [i for i, a in enumerate(accessions) if a != ""]
        else:
            children = []
            if not isinstance(super_cls_accession, list):
                super_cls_accession = [super_cls_accession]
            for sp_accession in super_cls_accession:

                for child, parent, key in self.ms_obo.in_edges(
                    sp_accession, keys=True
                ):
                    if key != "is_a":
                        continue
                    children.append(child)
            filtered_idx = [
                i for i, a in enumerate(accessions) if a in children
            ]

        result = {
            k: v
            for i, (k, v) in enumerate(element.items())
            if i in filtered_idx
        }

        # hacky fix for https://github.com/levitsky/pyteomics/issues/150
        for k, v in result.items():
            # check if v is list
            if isinstance(v, list):
                # if every value in list is the same
                if all(x == v[0] for x in v):
                    # set the value to the first element
                    result[k] = v[0]

        return result



def iterfind_when(
    source, target_name, condition_name, stack_predicate, **kwargs
):
    """Iteratively parse XML stream, yielding matching XML elements.

    Yields XML elements matching target_name as long as earlier in the tree
    a condition_name element satisfies stack_predicate, a callable that takes
    a single etree.Element and returns a bool.

    Args:
        source: File-like object over an XML document
        target_name: Name of the XML tag to parse until
        condition_name: Name to start parsing at when stack_predicate evaluates
            to true on this element
        stack_predicate: Function called with a single etree.Element that
            determines if the sub-tree should be parsed
        **kwargs: Additional arguments passed to source._get_info_smart

    Yields:
        lxml.etree.Element
    """
    g = etree.iterparse(source, ("start", "end"), remove_comments=True)
    state = False
    history = []
    for event, tag in g:
        lc_name = _local_name(tag)
        if event == "start":
            if lc_name == condition_name:
                state = stack_predicate(tag)
        else:
            if lc_name == target_name and state:
                # noinspection PyProtectedMember
                value = source._get_info_smart(tag, **kwargs)
                for t in history:
                    t.clear()
                history.clear()
                yield value
            elif state:
                history.append(tag)
            elif not state:
                tag.clear()


class SqliteMzIdParser(MzIdParser):

    def write_new_upload(self):
        """Overrides base class function - not needed for xiSPEC."""
        try:
            filename = os.path.basename(self.mzid_path)
            upload_data = {
                "id": self.writer.upload_id,
                "identification_file_name": filename,
                "project_id": self.writer.pxid,
                "identification_file_name_clean": re.sub(
                    r"[^0-9a-zA-Z-]+", "-", filename
                ),
            }
            table = "upload"

            self.writer.write_data(table, upload_data)
        except SQLAlchemyError as e:
            print(f"Error during database insert: {e}")


class XiSpecMzIdParser(MzIdParser):

    def write_new_upload(self):
        """Overrides base class function - not needed for xiSPEC."""
        self.writer.upload_id = 1
        pass

    def upload_info(self):
        """Overrides base class function - not needed for xiSPEC."""
        pass

    # def parse_db_sequences(self):
    #     """Overrides base class function - not needed for xiSPEC."""
    #     pass

    def fill_in_missing_scores(self):
        # Fill missing scores with
        score_fill_start_time = time()
        self.logger.info("fill in missing scores - start")
        self.writer.fill_in_missing_scores()
        self.logger.info(
            "fill in missing scores - done. Time: {}".format(
                round(time() - score_fill_start_time, 2)
            )
        )

    def write_other_info(self):
        """Overrides base class function - not needed for xiSPEC."""
        pass
