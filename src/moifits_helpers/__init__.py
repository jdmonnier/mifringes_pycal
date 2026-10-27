"""General-purpose interferometry helpers, written to move into moifits.

Scope follows moifits (jdmonnier/moifits): OIFITS readers and writers, OIFITS tools,
plotting from OIFITS files, physical models, fitting utilities; anything repeatable and
general for interferometrists. Code style follows JDM's MIFRINGES design brief
(~/PYTHON/MIFRINGES/mifringes/docs/mifringes_design_brief.md); see README.md here.
Modules import nothing from mircx_pycal, so each can be copied into moifits unchanged.
Import modules directly: `from moifits_helpers import covariance`.
"""
