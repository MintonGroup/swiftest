:func:`swiftest.visualize.ring_mass` sums the ring's bins with the areas the solver uses, :math:`\pi X^3 \Delta X / 4`
with :math:`X = 2 \sqrt{r}`, so the mass it gives matches the solver's to round-off; it used :math:`2 \pi r \Delta r`,
which differs at second order in the bin width.
