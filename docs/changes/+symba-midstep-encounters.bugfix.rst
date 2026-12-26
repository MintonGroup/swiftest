Bodies made by a collision partway through a SyMBA step now feel the bodies near them for the rest of the step. Their
encounters were found with the encounter radii of the recursion level the collision was found at, which are far smaller
than a debris field, so debris launched from a collision felt none of the target's gravity until the kick at the end of
the step: it coasted, then jumped, and how much of it fell back onto the target depended on the step size. The new
bodies' encounters are now found as every body's are at the start of a step, with the bodies in the recursion, and each
is placed at the shallower of its two bodies' levels. The rebuild after a collision also no longer rebuilt the whole
encounter lists at the collision's level: that dropped the encounters of bodies elsewhere in the system that were at
shallower levels, pulled bodies that had already been drifted to the end of the step into the recursion, and truncated
the list when it shrank. The pairs the lists held now go on as they were.
