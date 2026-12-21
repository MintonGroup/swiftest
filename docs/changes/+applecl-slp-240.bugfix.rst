Builds with Apple Clang no longer report a spurious ``IEEE_DIVIDE_BY_ZERO`` at exit after a hit-and-run collision: the
accretion efficiency model is compiled without the SLP vectorizer, whose two-lane divide had a zero in its unused lane.
Results are unchanged.
