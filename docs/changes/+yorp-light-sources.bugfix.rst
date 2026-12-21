YORP torques are now computed from the bodies that shine, as the Yarkovsky force is, in this simulation or its external
perturbers (:issue:`268`). Each source's torque follows its luminosity and the orbit along which its direction turns, with
the obliquity measured from that orbit's normal: the body's own orbit for a luminous central body, and the central body's
orbit about the source otherwise. Before, the torque was always scaled by the body's orbit about the central body as if
the central body were the modern Sun, so a satellite lit by the Sun of an external perturber simulation (a moon of Mars,
say) felt a torque as if it orbited the Sun at its distance from the planet, about 10⁸ times too strong. ``run`` refuses
YORP when no body has a luminosity.
