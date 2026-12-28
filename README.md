# FairVUS

A research tool that checks whether a DNA variant is too common in a single ancestry
group to cause a rare inherited disease.

**Live site:** ADD YOUR LINK AFTER STEP 5 BELOW

Research use only. FairVUS does not classify variants and must not be used for medical decisions.

## Put this online for free (GitHub Pages)

1. On github.com click **New repository**. Name it `fairvus`. Choose **Public**. Click
   **Create repository**.
2. Click **uploading an existing file**.
3. Drag in `index.html`, `data.js` and this `README.md`. Click **Commit changes**.
4. Open the **Settings** tab, then **Pages** in the left menu.
5. Under "Build and deployment", set Source to **Deploy from a branch**, Branch to
   **main** and folder to **/ (root)**. Click **Save**.
6. Wait two or three minutes, then reload the Pages settings page. Your address appears
   at the top, in the form `https://YOURNAME.github.io/fairvus/`.
7. Paste that address next to "Live site" above and commit the change.

## Method

- Allele counts: gnomAD v4 joint frequencies
- Frequency limit: Whiffin N, Minikel E, Walsh R, et al. *Genetics in Medicine*
  19:1151-1158 (2017)
- 95% filtering allele frequency calculated separately for five genetic ancestry groups

## Files

| File | What it is |
|---|---|
| `index.html` | The whole site: layout, statistics and charts |
| `data.js` | 477 real HBB variants from gnomAD v4 |

The Python version of FairVUS, which reads any gene from the gnomAD API and adds
ClinVar classifications, is in a separate repository.
