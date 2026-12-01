"""Tests for studio support."""
from mdscope.studio.model import new_document


def rmsd_document():
    doc = new_document()
    doc["analyses"]["rmsd"]["enabled"] = True
    return doc
