import os

from parser.paths import hide_paths
from parser.schema_validate import schema_validate_with_messages


def test_file_path_becomes_basename():
    msg = "[Errno 2] No such file or directory: '/srv/jobs/abc/peaklists/run1.mgf'"
    assert hide_paths(msg, "/srv/jobs/abc/peaklists/run1.mgf") == \
        "[Errno 2] No such file or directory: 'run1.mgf'"


def test_directory_hides_sibling_files():
    msg = "No such file or directory: '/srv/jobs/abc/peaklists/run1.mgf.gz'"
    out = hide_paths(msg, "/srv/jobs/abc/peaklists/run1.mgf", "/srv/jobs/abc/peaklists")
    assert out == "No such file or directory: 'run1.mgf.gz'"


def test_relative_path_also_hides_absolute_form(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    msg = f"{tmp_path}{os.sep}x.mzid:3: parser error"
    assert hide_paths(msg, "x.mzid") == "x.mzid:3: parser error"


def test_empty_and_root_paths_are_ignored():
    msg = "a/b/c"
    assert hide_paths(msg, None, "", "/") == "a/b/c"


def test_xmllint_messages_have_no_directory(tmp_path):
    bad = tmp_path / "bad.mzid"
    bad.write_text(
        '<?xml version="1.0"?>\n'
        '<MzIdentML xmlns="http://psidev.info/psi/pi/mzIdentML/1.3" version="1.3.0">\n'
        "<unclosed>\n"
        "</MzIdentML>\n"
    )
    ok, _version, messages = schema_validate_with_messages(str(bad))
    assert not ok
    assert any("bad.mzid" in m for m in messages)
    assert not any(str(tmp_path) in m for m in messages)
