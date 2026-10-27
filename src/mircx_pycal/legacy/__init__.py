"""Frozen legacy path (GUI phase G0, 2026-10-26): the IDL-exact transfer function.

`legacy/transfer.py` is the transfer module as it stood when the per-cell engine was
built (`git log --follow` shows its history), moved here verbatim apart from two
relative imports. It is used only by `pycal --legacy-quirks` and the IDL oracle tests
(`tests/test_section_g.py`, `test_section_k.py`, `test_end_to_end.py`), and it is never
edited again: the live engine in `mircx_pycal/transfer.py` can change shape without
touching it. It goes away with the legacy path at milestone 1 (SCOPE.md decision 1).
"""
