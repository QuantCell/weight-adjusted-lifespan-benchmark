# Search provenance

PubMed was searched on 2026-09-03 using the query below, with 2,047 records returned.

```text
("caloric restriction"[tiab] OR "calorie restriction"[tiab] OR "dietary restriction"[tiab] OR "food restriction"[tiab] OR "energy restriction"[tiab] OR "diet restriction"[tiab] OR "underfeeding"[tiab] OR "restricted feeding"[tiab] OR "food-restricted"[tiab] OR "diet-restricted"[tiab] OR "calorie-restricted"[tiab] OR "calorically restricted"[tiab] OR "caloric restricted"[tiab]) AND ("lifespan"[tiab] OR "life span"[tiab] OR "longevity"[tiab] OR "survival"[tiab] OR "mortality"[tiab] OR "life expectancy"[tiab]) AND ("Mice"[Mesh] OR "Rats"[Mesh] OR "Rodentia"[Mesh] OR mouse[tiab] OR mice[tiab] OR rat[tiab] OR rats[tiab] OR rodent[tiab] OR rodents[tiab]) NOT (review[pt] OR comment[pt] OR editorial[pt] OR "meta-analysis"[pt] OR "systematic review"[pt]) OR (CR[tiab] AND (lifespan[ti] OR "life span"[ti] OR longevity[ti] OR "life expectancy"[ti]) AND ("Mice"[Mesh] OR "Rats"[Mesh] OR "Rodentia"[Mesh] OR mouse[tiab] OR mice[tiab] OR rat[tiab] OR rats[tiab] OR rodent[tiab] OR rodents[tiab]) NOT (review[pt] OR comment[pt] OR editorial[pt] OR "meta-analysis"[pt] OR "systematic review"[pt]))
```

The supplementary database searches were run on 2026-09-04. Europe PMC returned 2,016 records with the query below.

```text
(TITLE_ABS:"caloric restriction" OR TITLE_ABS:"calorie restriction" OR TITLE_ABS:"dietary restriction" OR TITLE_ABS:"food restriction" OR TITLE_ABS:"energy restriction" OR TITLE_ABS:"diet restriction" OR TITLE_ABS:"underfeeding" OR TITLE_ABS:"restricted feeding" OR TITLE_ABS:"food-restricted" OR TITLE_ABS:"diet-restricted" OR TITLE_ABS:"calorie-restricted" OR TITLE_ABS:"calorically restricted") AND (TITLE_ABS:"lifespan" OR TITLE_ABS:"life span" OR TITLE_ABS:"longevity" OR TITLE_ABS:"survival" OR TITLE_ABS:"mortality" OR TITLE_ABS:"life expectancy") AND (TITLE_ABS:"mice" OR TITLE_ABS:"mouse" OR TITLE_ABS:"rat" OR TITLE_ABS:"rats" OR TITLE_ABS:"rodent" OR TITLE_ABS:"rodents") NOT (PUB_TYPE:"Review" OR PUB_TYPE:"Editorial" OR PUB_TYPE:"Comment")
```

OpenAlex returned 3,282 records using the following filter with `type:article`.

```text
title_and_abstract.search:("caloric restriction" OR "calorie restriction" OR "dietary restriction" OR "food restriction" OR "energy restriction" OR "diet restriction" OR "underfeeding" OR "restricted feeding" OR "food-restricted" OR "diet-restricted" OR "calorie-restricted" OR "calorically restricted") AND ("lifespan" OR "life span" OR "longevity" OR "survival" OR "mortality" OR "life expectancy") AND ("mice" OR "mouse" OR "rat" OR "rats" OR "rodent" OR "rodents")
```

Citation checking identified two additional reports. Records were deduplicated by PMID, DOI or a distinctive normalized title. Supplementary database records were prescreened for restriction, lifespan and rodent terms and eligible publication types. The [flow counts](prisma_flow.csv) and [record-level dispositions](prisma_screening_ledger.csv) give the final results. One reviewer screened records and assessed full texts. The protocol was not prospectively registered.
