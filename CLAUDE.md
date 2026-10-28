# Working notes for agents

Read `SCOPE.md` first, then `HANDOFF.md` (state of the last session: uncommitted G4b, open K items). Rules that matter:
- Acceptance = match current IDL (`/Users/monnier/Subversion`, read-only) on dumped intermediates with `legacy_quirks=True`; confirmed bugs are fixed by default (see SCOPE decision 1).
- Every ported function cites its IDL source file and line range.
- Every ported function has a pytest against an IDL dump in `idl_oracle/`.
- Never write into the IDL tree or `/Volumes/MYSTICRAID6`; never commit data or run outputs.
- Keep docs short: `SCOPE.md`, `docs/design_brief.md` (code rules), `docs/idl_inventory.md` (status), `docs/decisions.md` (science choices + quirks).
- Public docs, updated per script section: `docs/methods.md` (methods), `docs/user_guide.md` (HOW-TO).
- Ask the science lead why the IDL does things as we go (intent, history, physics); record answers in `docs/methods.md` or `docs/decisions.md`.
- Code style: `docs/design_brief.md` (JDM's MIFRINGES design brief applied to pycal:
  functional and data-oriented, coherent modules, I/O separate from computation, explicit
  RNG/precision/missing-data rules, type hints on public functions, logging, no plotting
  from numerical code, explicit tolerances). Not moifits' current code style.
- Shared code goes to `src/moifits_helpers/` (README there): any routine that is
  repeatable and general for interferometrists (OIFITS read/write, OIFITS tools, plotting
  from an OIFITS file, physical models) — the *scope* of `jdmonnier/moifits` — is written
  semi-standalone with no `mircx_pycal` imports, so it can move to moifits later. When a
  function could go either way, ask the science lead "moifits_helper or pycal?" first.
- Python env: `conda activate mifringes` (/usr/local/anaconda/envs/mifringes). Don't install into it without asking.
- At every commit: audit and update `docs/methods.md`, `docs/user_guide.md`, `docs/decisions.md` and `docs/idl_inventory.md` so they match the code (mark agreed-but-unbuilt items *(planned)*).
