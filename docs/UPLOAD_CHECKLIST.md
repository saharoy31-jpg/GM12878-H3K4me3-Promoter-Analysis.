# Before sharing on GitHub

- [ ] Mentor/team approves repository visibility and research/data sharing.
- [ ] Add verified original Python/R/Bash/AWK scripts, not reconstructed guesses.
- [ ] Inspect scripts for tokens, passwords, names and institutional paths.
- [ ] Add final plots with captions and provenance.
- [ ] Add small validated summary outputs with units and accurate denominators.
- [ ] Check exact ENCODE/SRA IDs, reference GTF and peak sets.
- [ ] Verify all README numbers from exported result files.
- [ ] Record exact command lines, version numbers and checksums.
- [ ] Explain what is exploratory, completed and pending.
- [ ] Confirm collaborator attribution and authorship with team.
- [ ] Decide license only after institutional/team clearance.

## From Windows to a newly created repository

```powershell
git clone https://github.com/OWNER/GM12878-H3K4me3-Promoter-Analysis.git
cd GM12878-H3K4me3-Promoter-Analysis
# Add files from this ZIP to the repository directory, then:
git add .
git commit -m "docs: initialize reproducible GM12878 research repository"
git push origin main
```

Replace OWNER with the actual GitHub account. The above assumes an existing initialized `main` branch; if you create a new empty repository without README, initialize your branch locally before pushing.
