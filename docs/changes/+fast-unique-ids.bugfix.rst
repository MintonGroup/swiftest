Setting up a run with many bodies no longer takes minutes. The check that every body has a unique id, and the grouping of
ids and times in the collision and encounter records, found each next value by a scan of the whole array, which cost
O(n²): a million test particles spent more than 15 minutes there before the first step. They now sort once.
