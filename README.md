# Conjecture 152: a recount outside Iceland

**Do more short DNA duplications trace back to mothers outside Iceland?** Across two US family datasets, 26 of 100 hotspot duplications traced to mothers and at most seven to fathers. **At least 67 remained untraced.** The missing origins matter when interpreting that imbalance.

This independent recount of [conjecture 152](https://conjectures.claude.com/genome-gazing/152) on Anthropic’s Claude Conjectures site compares Icelandic, SSC and SPARK families at **2,899 reconstructed hotspots**. It concerns duplications of three or four DNA bases. The pooled US counts summarize the observations. Neither US cohort on its own rules out an even split under the conservative tracing assumption.

**[Open the interactive page](https://patrickiben.github.io/conjecture-152/)** to compare the counts and to see how uneven the tracing would have to be to explain them.

**[Watch the film · 5:59](https://youtu.be/Xs3vUGE08Y8)** for a walk through the recount and what it doesn't settle.

[Kamen Levi’s earlier analysis](https://doi.org/10.5281/zenodo.25453272) reported enrichment and a maternal lean outside Iceland before this recount.

## Files

- `hotspots.bed`: 2,899 hotspots (GRCh38, zero-based), redrawn from gnomAD v4.1.1 genomes alone. The conjecture's page describes its own list of 2,785 but does not include it.
- `check152.py` and `sheets.py`: the recount. It needs Python 3.9 or later and no packages.
- `expected_output.txt`: what it prints for `hotspots.bed`.
- `docs/index.html`: the interactive page. Its 1000 Genomes counts and its long-read ratio come from checks that are not in this repository. Its other counts are in `expected_output.txt` or are sums of counts there.

Claude Code wrote the recount and built the interactive page. OpenAI Codex wrote the program that drew the hotspot list.

The recount covers the parent of origin only. The enrichment, the comparison of labels between methods and the 1000 Genomes read checks are not part of it.

## Run it

1. Download the Icelandic release from https://doi.org/10.5281/zenodo.14025565 (the zip file, about 8 MB).
2. Download Additional file 2 of Turner 2026 from https://doi.org/10.1186/s40246-026-00961-8 (the Excel file with Tables S2 and S3, about 134 MB).
3. Have a GRCh38 genome in FASTA format, with chromosomes named chr1, chr2 and so on, and its `.fai` index beside it (`samtools faidx GRCh38.fa`).
4. Run it, and compare the result with `expected_output.txt`. It takes a few minutes.

```bash
python3 check152.py PalssonEtAl_Nature_2024-v1.0.0.zip TURNER.xlsx hotspots.bed GRCh38.fa
```

**To test another list,** such as the conjecture's own 2,785 intervals, give its BED file in place of `hotspots.bed`.

## How it counts

- A site counts once. A duplication is an inserted copy of the 3 or 4 bases beside it, where those bases stand only once.
- As on the conjecture's page, small counts are shown as limits: below five for Iceland, below 11 for SSC and SPARK. A P value beside a limit is computed at that limit. Where any other small count would enter, no P value is given.
- P values are exact, one-sided and rounded up.

## How the hotspots were drawn

The variants came from a public copy of the gnomAD v4.1.1 genomes (https://huggingface.co/datasets/altar-genomics/gnomad-4.1.1-genomes), autosomes only. Rare duplications of 3 or 4 bases (allele count 1 to 5, passing gnomAD's filters) were counted in 1,000-base windows placed every 100 bases. Windows with at least five, and far more than their 1 Mb neighborhood would give by chance (Poisson P ≤ 10⁻⁶), were kept, and overlapping ones were merged. Variants seen only in East or South Asian groups were left out, for testing. When the list was drawn, the conjecture's page and earlier Icelandic results were known. It was fixed before the SSC and SPARK calls were joined to it. On the Icelandic release, it gives the page's own counts.

## Limits

- The list is a reconstruction, not the conjecture's own.
- SSC and SPARK went through one pipeline and come from autism families.
- The plan, written before the calls were joined to the hotspots but not registered, tested SSC and SPARK separately. With the fathers at their limit of seven, neither is significant alone, so the pooled P values are descriptive.
- The split by type of change was made after seeing the data.

## Sources

- Icelandic mutations: Palsson et al. 2024, https://doi.org/10.5281/zenodo.14025565
- SSC and SPARK mutations: Turner 2026, https://doi.org/10.1186/s40246-026-00961-8
- Earlier report of the enrichment and a maternal lean outside Iceland: Kamen Levi, https://doi.org/10.5281/zenodo.25453272

## License

MIT, see `LICENSE`.
