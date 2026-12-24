Added :meth:`Simulation.replay_encounter`, which integrates through an encounter again in detail from the output frame
before it. A run can save only the closest approaches (``encounter_save="CLOSEST"``) and replay the encounters that need
their trajectories afterwards, instead of saving every substep of every encounter. The replay ends on the original's
next frame bit for bit, and warns if it does not. Changing ``encounter_save`` on a restart no longer warns that the run
will differ, since it changes only what is saved.
