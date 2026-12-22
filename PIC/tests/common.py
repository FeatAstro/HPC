"""Makes the C++ module `pic` importable from build/ (or from $PIC_BUILD_DIR)."""
import os
import sys

BUILD = os.path.abspath(os.environ.get("PIC_BUILD_DIR", os.path.join(os.path.dirname(__file__), "..", "build")))
sys.path.insert(0, BUILD)
import pic  # noqa: E402,F401
