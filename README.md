# CORASON

**CORe Analysis of Syntenic Orthologs to prioritize Natural Product Biosynthetic Gene
Clusters** — a Python reimplementation.

Given a query protein and a set of annotated genomes, CORASON finds homologs of the
query, extracts the biosynthetic gene cluster around each one, identifies the genes
shared across every cluster (the *core*), and builds a phylogeny from that core to
show how the clusters are related.

Original method: [Navarro-Muñoz *et al.*, *Nature Chemical Biology* 2020](https://www.nature.com/articles/s41589-019-0400-9).
This is a rewrite of the [Perl implementation](https://github.com/nselem/corason) with a
modern toolchain, GenBank-first input, and an interactive HTML report.

## Status

Under active development. 


## Quick start

```bash
pip install -e .

cd example/

corason run  -q ctg2_515.query -g ./genomes/ --rast_ids Example.Ids -s 501926 -o ./results/

open results/report.html
```

## Documentation

- [Installation](docs/installation.md)
- [Usage](docs/usage.md)
- [Differences from the Perl implementation](docs/perl-differences.md)
