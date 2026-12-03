"""Keep server paths out of messages that may be shown to the uploader."""

import os


def hide_paths(text: str, *paths: str | None) -> str:
    """Replace each of ``paths`` in ``text`` with its basename.

    Error text from libraries and tools (xmllint, lxml, open()) often contains
    the full path of the file being read. Pass every path the message might
    contain; both the path as given and its absolute form are replaced, and
    the longer ones first, so a directory never cuts a file's path short.
    """
    text = str(text)
    variants = set()
    for p in paths:
        if not p:
            continue
        p = str(p)
        variants.add(p)
        variants.add(os.path.abspath(p))
    for p in sorted(variants, key=len, reverse=True):
        stripped = p.rstrip("/\\")
        if not stripped:  # "/" itself: nothing to hide, and replacing it would eat every "/"
            continue
        name = os.path.basename(stripped)
        text = text.replace(stripped + os.sep, "")
        text = text.replace(stripped, name)
    return text
