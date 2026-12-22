A ``tstep_out`` given before the step size is known now takes effect when ``dt`` is set later with ``set_parameter``,
so ``save()`` writes the matching ``istep_out``; before, the saved parameter file kept ``istep_out: 1`` and wrote a
frame every step. ``save()`` warns if it still cannot apply ``tstep_out`` because no step size is set (issue #278).
