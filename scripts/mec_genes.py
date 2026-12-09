"""Single definition of the mec gene sets.

These were previously written out separately in build_amr_tables.py, in
determinant_classes.py and in the analysis notebook. A correction applied to
only some of those places produced inconsistent results, so they live here now
and tests/test_mec_definition.py asserts that the notebook's own literal still
agrees with MEC_COMPLEX_GENES.
"""

# Carriage of one of these defines mec status, the genotypic MRSA proxy.
MEC_STATUS_GENES = frozenset({"mecA", "mecC"})

# The whole mec gene complex, excluded when counting the non-mec complement.
# mecR1 and mecI are SCCmec components reported as acquired genes, so counting
# them as non-mec determinants would inflate the mec-positive group with parts
# of the very element that defines the grouping.
MEC_COMPLEX_GENES = frozenset({"mecA", "mecB", "mecC", "mecR1", "mecI"})
