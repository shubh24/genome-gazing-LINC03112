# Do public reports describe outcomes for these five changes?

**We found no linked health outcome. We cannot tell whether a person with two interrupted copies had typical development or a health problem.** A record in a population frequency table does not give the medical history of a person.

## Tests on 20 December 2026

We used the [five changes](../natural/README.md) from the human genome screen. The coordinates below use GRCh38 and count the first base as 1.

| Variant | X position | Change on reference strand | GWAS Catalog associations | Europe PMC search hits |
|---|---:|---|---:|---:|
| rs1313712262 | 2584065 | C to T | 0 | 0 |
| rs2046169077 | 2584077 | G to T | 0 | 0 |
| rs2046169514 | 2584153 | A to G | 0 | 0 |
| rs1388850902 | 2584027 | C to G | 0 | 0 |
| rs2046169388 | 2584128 | G to A | 0 | 0 |

The [GWAS Catalog](https://www.ebi.ac.uk/gwas/docs/news/rest-api-v2-migration-guide/) search used the v2 association endpoint with the rs_id filter. The legacy endpoint had closed. [Europe PMC](https://europepmc.org/RestfulWebService) searches used each identifier as a text query. Ensembl listed no alternative identifiers for these five variants. The positive control rs429358 returned 1,468 associations, 4,704 search hits and multiple aliases. This confirms that the queries can return data. It does not establish sensitivity for rare changes. A paper can describe an interval or report a change only in supplementary data. An identifier can also refer to several alternate alleles. At X position 2584077 only the G to T change predicts an early stop among the two observed alternatives.

## FinnGen and limits

We checked the [FinnGen R12 PheWeb](https://finngen.gitbook.io/documentation/methods/pheweb) variant endpoint by coordinate and allele. We tested both X and 23 as chromosome labels. Every target returned HTTP 404. Three nearby sites in the shared X and Y region also returned 404. These sites were rs7052922, rs6641969 and rs7880967. The control on chromosome 19 returned a record. We could not confirm local coverage. The FinnGen search therefore gives **no usable result**. We cannot infer the number of carriers or the absence of an effect.

The study data we checked do not identify people who carry two different changes on separate copies. We did not use individual medical records or restricted UK Biobank data. A useful published result would give the number of people with both copies affected, evidence for the location of each change on a separate copy, and outcomes compared with an appropriate reference group.

## Reproduce

Run `python3 search.py` here with Python 3.11 or later and curl. It reads [the saved variant table](../natural/variants.csv). The [query log](results.csv) gives each public URL, HTTP status and count or lookup status. Counts can change with each release. The script uses temporary files and retains no participant data.
