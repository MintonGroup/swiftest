Coarray runs now hand each image only its own block of test particles at the start of a run and when rebalancing.
Before, image 1 broadcast every particle to every image, and each image then threw away the ones it did not keep.
That broadcast took most of the setup time of a large run (about 280 s of a 1,000,000-particle run on 64 images with
OpenCoarrays).
