# Running the heavy jobs on HTCondor

The shell available to this session is a sandboxed Linux VM on the Mac, not the
Mac's own terminal: it has no SSH keys, no condor tools, and the submit hosts do
not resolve from it. So the cluster has to be driven from a real Terminal
window. Everything the job needs is prepared here; two commands run it.

From the Mac's Terminal, with the project folder as the working directory:

    scp -r cluster <user>@<submit-host>:~/msv_meme/
    ssh <user>@<submit-host> "cd msv_meme && bash run_all.sh"

run_all.sh does the three stages in order and blocks until each finishes: gene
trees with IQ-TREE, labelling the MSV-A stem, then MEME. When it returns:

    scp '<user>@<submit-host>:~/msv_meme/out/*.meme.json' results/hyphy/

Then say the word and the JSONs get parsed and mapped onto the structure here.

## What the job is

MEME, episodic diversifying selection site by site, restricted to the MSV-A stem
branch, on the full alignments rather than the 96-genome representative subset:
931 genomes for CP, 921 for RepA, 808 for MP. That is the same test already run
locally on the subset; the full set is what makes the site list defensible, and
it is too slow for a laptop.

Inputs are built by scripts/extract_genes.py and the stem is labelled by
scripts/label_stem.py, both in this repository, so the job can be rebuilt from
the alignment alone.

## Files

- `run_all.sh` - the driver: submits both stages in order and waits
- `trees.sub`, `run_tree.sh` - stage 1, one IQ-TREE job per gene
- `label_stem.py`, `A_accessions.txt` - stage 2, marks the MSV-A stem branch
- `meme_full.sub`, `run_meme.sh` - stage 3, one MEME job per gene
- `inputs/` - the three full codon alignments (931, 808 and 921 genomes)

## Two things to check before submitting

The submit file uses the docker universe with the HyPhy biocontainer. If the
pool does not offer docker, drop `universe` and `docker_image`, uncomment the
`transfer_input_files` line that ships a conda environment tarball, and build
that tarball once with `scripts/setup_env.sh` on a Linux x86-64 machine.

Memory and disk are set for the CP job, the largest of the three. If a job goes
on hold for exceeding them, raise `request_memory` and resubmit; HTCondor will
say which limit it hit.
