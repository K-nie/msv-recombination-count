# What this repository is, and what was taken out of it

This is a fresh repository, not a filtered history. It was assembled from the
working copy of the project at the point the paper was submitted, and it has
one commit. The working repository it came from is not published, so nothing
here can be recovered from an earlier revision.

Four kinds of file were left out, and two kinds of string were rewritten.

**Left out.** The manuscript, its figures and its supplementary document; the
project's working notes, which record dead ends and decisions rather than
method; third-party PDFs of published papers; the scripts that typeset the
manuscript, count its words and audit its prose; superseded figure renders and
three withdrawn result tables that the paper cites nowhere.

**Rewritten.** Absolute paths under one author's home directory on the compute
cluster became `$CLUSTER_HOME`, which the README explains and the cluster
drivers require. Absolute interpreter paths in four script docstrings became
`python3`. The RDP5 run logs, whose directory listings carried a cluster
account name, were removed; their results tables are here.

**Deliberately kept.** `renv.lock` carries the author lists, maintainer names
and email addresses of the R packages the analysis pins. They are the upstream
package authors, published in each package's own metadata, and they are part of
what makes the lock file a record of what was installed. Among them is Julien
Claude, a co-author of the **ape** package. Nothing in that file is a name
belonging to this project, and none of it should be stripped.

Some script docstrings cite the project's working notes by number, as
`notes/22`. Those notes are not published. The method they describe is in the
paper and in its supplementary material, which carry the derivations, the
assumptions and the checks in full.
