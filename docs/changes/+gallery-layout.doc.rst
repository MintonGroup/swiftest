The example gallery is reorganized (:issue:`303`): the gallery scripts are in ``examples/python``, in five sections
(basic simulations, non-Keplerian forces, rotation and tides, collisions, rings), and the older standalone scripts are
in ``examples/standalone``. New gallery examples follow the Mars ring-moon cycle of Hesselbrock & Minton (2017) and the
formation of Miranda from an ancient ring of Uranus (Hesselbrock & Minton 2019), with animations, and the Fraggle
example now animates each collisional regime, including a four-body collision. The examples pass astropy quantities to
Swiftest and convert units with astropy instead of hard-coded factors.
