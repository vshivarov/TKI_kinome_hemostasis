# Software environment

`package_versions.csv` records versions present in the available accepted-revision session information. The exact `clubSandwich` version was not captured in that record and must be completed from the final analysis computer before release.

If a future complete reproduction is performed, record it by running:

```r
writeLines(capture.output(sessionInfo()), "environment/sessionInfo.txt")
```

An automatically generated lockfile should be committed only after it has been created and tested on the final analysis computer. No speculative lockfile is included.
