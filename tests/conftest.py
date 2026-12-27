"""Make the test suite runnable from a bare checkout, with no install step.

Without this, every test module fails to import with

    ModuleNotFoundError: No module named 'cdl'

unless the package has been installed first (`pip install -e .`). `verify.py`,
`verify_revision.py` and the scripts under `revision/` each carry the same
`sys.path` fallback; pytest collects test modules itself, so the fallback has to
live in a conftest to reach them. Installing the package still works and is still
the tidier choice for development -- it is simply no longer a prerequisite for
running the tests.
"""

import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "src"))
