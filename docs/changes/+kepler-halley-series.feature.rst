The vectorized Kepler solver evaluates the Stiefel functions with shorter series (to 1/9! and 1/11!) in its two
Halley steps, as WHFast512 does, and the full series only in the Newton step and the final evaluation that set the
result: about 10% faster, with results that change in the last bits.
