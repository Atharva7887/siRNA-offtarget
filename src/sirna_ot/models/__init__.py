"""Models (section 6.2), in the prescribed order.

1. Published-rule baselines (`sirna_ot.baselines`) -- the bar.
2. Batch-only control -- the floor.
3. Regularised linear + gradient-boosted trees -- not built yet.
4. Sequence-representation model -- only if 1-3 show signal exists.

`power.py` comes first in practice: it decides whether any of the above can be believed.
"""
