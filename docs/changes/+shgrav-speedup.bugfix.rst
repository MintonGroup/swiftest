Spherical harmonic gravity is several times faster and correct on the spin axis. The field now sets up its recurrence
factors, frame and rotation phase once per call rather than once per body. It takes cos and sin of m times the longitude
from a recurrence, and the powers of R/r from a running product. The bodies are spread over the OpenMP threads. On the
spin axis the azimuthal derivative of the order-1 terms was dropped, which put up to half of the field's acceleration in
error there. Close to the axis, sin(colatitude) is now taken from the position rather than from sqrt(1 - cos^2), which
lost digits.
