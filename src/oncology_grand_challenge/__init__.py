"""Package entrypoint delegating cleanly to reproduce_methods_study.main()."""

from __future__ import annotations


def main() -> int:
    from reproduce_methods_study import main as _repro_main

    return _repro_main()
