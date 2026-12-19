# Getting the GitHub repo and the Zenodo DOI

Both accounts have to be created and authorised by you — I can't sign in as you,
and the GitHub token in my workspace is invalid. Everything below is a command
or a click you run yourself. Total time is about 15 minutes.

Order matters: **the Zenodo switch must be ON before you create the GitHub
release**, or no DOI is minted and you have to cut a second release.

---

## Step 1 — Create the GitHub repository

If you have the `gh` CLI authenticated:

```bash
cd refolding-vs-recovery
git init
git add .
git commit -m "Data and code for the refolding vs sequence recovery paper"
gh repo create refolding-vs-recovery --public --source=. --remote=origin --push
```

If not, create it at https://github.com/new (public, no README — this folder
already has one), then:

```bash
cd refolding-vs-recovery
git init
git add .
git commit -m "Data and code for the refolding vs sequence recovery paper"
git branch -M main
git remote add origin https://github.com/krishnakantgupta-ai/refolding-vs-recovery.git
git push -u origin main
```

Your account name is already filled in. Do the same in
`CITATION.cff` and in the README badge line.

The repository must be **public** for Zenodo to see it.

---

## Step 2 — Connect Zenodo

1. Go to https://zenodo.org and sign in with GitHub (top right, "Log in with
   GitHub"). This creates your Zenodo account and links it in one step.
2. Authorise the Zenodo app when GitHub asks. It needs `admin:repo_hook` and
   `read:org` so it can watch for releases.
3. Go to https://zenodo.org/account/settings/github/
4. Find `refolding-vs-recovery` in the list and flip its switch to **ON**.
   If it isn't listed, click "Sync now" at the top right.

Also link your ORCID while you are there, under Account → Linked accounts, so
the deposit carries 0000-0002-4703-6452.

---

## Step 3 — Cut the release that mints the DOI

```bash
git tag -a v1.0.0 -m "Version accompanying the JCIM submission"
git push origin v1.0.0
gh release create v1.0.0 --title "v1.0.0" --notes "Data and code accompanying the submitted manuscript."
```

Or create the release at
`https://github.com/krishnakantgupta-ai/refolding-vs-recovery/releases/new`.

Within a minute or two Zenodo archives the tagged snapshot and issues a DOI.
Check https://zenodo.org/account/settings/github/ — the repo row will show a
DOI badge.

---

## Step 4 — Which DOI to put in the paper

Zenodo gives you two:

| DOI | What it points to | Use it for |
|---|---|---|
| **Concept DOI** | always the newest version | the paper |
| Version DOI | the v1.0.0 snapshot only | a specific result |

Use the **concept DOI** in the Data and Software Availability section, so the
link stays valid if you cut a v1.1.0 after review. Zenodo shows it on the record
page as "Cite all versions".

Then replace both placeholders in the manuscript:

- `DOI XX.XXXX/zenodo.XXXXXXX` → your concept DOI
- `https://github.com/krishnakantgupta-ai/refolding-vs-recovery` → your real URL

And add the badge to the top of `README.md`:

```markdown
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX)
```

---

## Step 5 — Check before you submit

- [ ] Repository is public and the DOI link resolves from a logged-out browser
- [ ] `data/` actually contains the design, pocket and refolding tables, not
      just empty folders
- [ ] No large binaries committed directly — predicted structures over ~50 MB
      total should go into the Zenodo deposit rather than git
- [ ] `CITATION.cff` has your real GitHub URL
- [ ] The manuscript's placeholders are replaced

## What still needs filling

These folders are scaffolding. The files from your BRAF runs are what make the
deposit real:

| Folder | What goes in |
|---|---|
| `data/designs/` | the 336 design sequences with per-design metrics, plus the expanded 6SYI set |
| `data/pockets/` | fpocket output for all six candidate sites |
| `data/refolding/` | per-sample ipTM and peptide RMSD for all 165 predicted structures, and the Boltz-2 input YAMLs |
| `structures/` | the predicted complexes |
| `figures/` | the four figure panels at 400 dpi |
