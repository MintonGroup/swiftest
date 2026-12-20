Dumping output one frame at a time no longer slows down as the run goes on. Every dump reopened each output stream to
append to it and read the whole stream again to find where its valid data ended, so a run's dumps cost time quadratic in
its number of frames (3652 one-frame dumps took 38 s; they now take 2.5 s). A stream that the run itself closed is
reopened where it ended, as long as its size has not changed since; any other stream, such as one left by a crash, is
still scanned and healed.
