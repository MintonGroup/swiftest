Reading the output of a run that is still going no longer fails when the read catches the solver writing a frame. A
stream that ends partway through a record batch is read up to that batch. Frames whose bodies are not yet all written
are left out, with a warning, and a later read picks them up.
