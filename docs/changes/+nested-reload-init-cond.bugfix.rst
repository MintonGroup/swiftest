A nested simulation that was saved but not yet run can be read back and saved again. Reading it back left the external
perturber simulation without its initial conditions, so ``save()`` failed.
