``shgrav_acc_points`` can also return the potential of the degree 1 and up terms (optional argument ``pot``), from the
same recurrence and with the same degrees as the acceleration, so that the acceleration is minus its gradient. This is
much cheaper than ``shgrav_pot_one`` per point, and costs nothing when it is not asked for.
