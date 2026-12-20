Coarray runs no longer slow down after test particles collide. Each collision asked every image for its latest
collision id inside a ``critical`` construct, which waited until every image made progress in MPI: a large fraction of a
second per collision, so a ring whose particles hit a moon ran several times slower on the images where they did. Each
image now hands out ids from its own residue class modulo the number of images, so ids stay unique without the wait.

Coarray runs now save the collisions of test particles on every image. Only Image 1 wrote its collisions, and the
other images threw theirs away. Images 2 and up now write theirs to shards, ``collisions.part_NNNN.arrows`` and
``collision_bodies.part_NNNN.arrows``. The reader merges the shards in, in order of time. A restart cuts each shard back to
the restart time, and every image hands out new ids above the largest one saved in any of them.
