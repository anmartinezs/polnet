"""Entry point of ``python -m polnet``: runs :func:`polnet.cli.app`."""

import sys

from polnet.cli import app

sys.exit(app())
