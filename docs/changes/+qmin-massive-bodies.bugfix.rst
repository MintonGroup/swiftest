The qmin check (``CHK_QMIN``) now discards massive bodies in WHM, RMVS and Helio. It skips bodies inside a massive
body's Hill sphere, and each massive body was counted as inside its own, so none was ever discarded for a small
pericenter distance. SyMBA was not affected (issue #275).
