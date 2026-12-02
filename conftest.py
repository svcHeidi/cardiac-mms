"""pytest configuration.

Tests marked `cardiacfoam` compare the generators with the C++ reference headers
of a cardiacFoam checkout.  They run when CARDIACFOAM_ROOT names that checkout
and are skipped otherwise, so the suite passes with Python alone.  With the
variable set, the parity harness of that checkout (OpenFOAM applications under
tutorials/manufacturedSolutions/parity) is importable too.
"""

import os
import sys

import pytest


def _root():
    root = os.environ.get("CARDIACFOAM_ROOT")
    if root and os.path.isdir(os.path.join(root, "src", "verificationModels")):
        return root
    return None


_ROOT = _root()
if _ROOT:
    sys.path.append(os.path.join(_ROOT, "tutorials", "manufacturedSolutions"))


def pytest_collection_modifyitems(config, items):
    if _ROOT:
        return
    skip = pytest.mark.skip(
        reason="needs a cardiacFoam checkout: set CARDIACFOAM_ROOT to its top directory")
    for item in items:
        if "cardiacfoam" in item.keywords:
            item.add_marker(skip)
