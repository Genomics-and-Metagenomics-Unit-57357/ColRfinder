"""
ColRfinder
==========
A colistin-resistance classifier for bacterial genome assemblies, built on
AMRFinderPlus with a BLAST-based check of the mgrB promoter + gene locus
(including identification of inserted IS elements).

The decision rule lives in colrfinder.classify and is the classifier of
build_cv_lists.py, so a call made here is the call the sample gets in
cross-validation.
"""

__version__ = "2.0.0"
