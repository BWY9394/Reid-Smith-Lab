# Quick walkthrough for building GO term database

#### _Disclaimer_
This was written in 10 minutes there will be errors until I have time to proofread/test further.

## Necessary files
Your annotation file from same genome release you used for mapping

Annotation file:
- Vunguiculata_540_v1.2.P14.annotation_info

Packages:
- Building the database
```
 library(dplyr)
 library(tidyr)
 library(GO.db)
```

- Running the GO term analysis:
```
 library(clusterProfiler)
 library(GOSemSim)
```

## To run
```r
#Load in annotation fille
annotations <- read.delim("P:/LAB - OPV - Dugald_Reid/Genomics/Reference Genomes/Vunguiculata/v1.2/annotation/Vunguiculata_540_v1.2.P14.annotation_info.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)

#start cleaning to prepare dataset for building the GO term database for cowpea
df_filtered2 <- read.csv("Vunguiculata_540_v1.2.P14.annotation_info.csv")
gene_info <- df_filtered2[,c(2,10)]
colnames(gene_info)
gene_info <- dplyr::rename(gene_info,GID = geneID) #"toreplace"= "originalcolumn"
gene_info %>%
  filter(is.na(GID)) %>%
  distinct(GID)
gene_info$CHROMOSOME <- sub("Vigun([0-9]+)g.*", "\\1", gene_info$GID)
fsym <- gene_info[,c(1,3)]

#create GO table
safe_ontology <- function(goid) {
  term <- GOTERM[[goid]]
  if (is.null(term)) return(NA_character_)
  Ontology(term)
}



go_table <- df_filtered2 %>%
  dplyr::select(GID = geneID, GO) %>%
  dplyr::filter(GO != "") %>%
  tidyr::separate_rows(GO, sep = "[ ]+") %>%
    dplyr::mutate(
    EVIDENCE = "IEA",
    ontology = vapply(GO, safe_ontology, FUN.VALUE = character(1))
  )


go_table %>%
  filter(is.na(ontology)) %>%
  distinct(GO)

go_table <- go_table %>%
  filter(!GO %in% c("GO:0016573","GO:0016571","GO:0034968",
                       "GO:0016575","GO:0018142","GO:0035065","GO:0016570"))

colnames(go_table)

#table created, now make GO term db
library(AnnotationForge)

dir.create("output4")

file.remove("output3/org.Vigna.unguiculata.eg.sqlite")
unlink("output3/org.Vunguiculata.eg.sqlite", force = TRUE)
file.access("output3", 2)  # returns 0 if writable
colnames(go_table)
go_table <- dplyr::rename(go_table,EVIDENCE = evidence) #"toreplace"= "originalcolumn"
go_table2 <- go_table[,c("GID","GO","EVIDENCE")] #requirements for GO db

makeOrgPackage(
  gene_info = fsym,
  go        = go_table2,
  version   = "0.1",
  maintainer= "B Wee Yang <b.weeyang@latrobe.edu.au>",  # <- must be First Last <email>
  author    = "B Wee Yang",                              # <- no comma
  outputDir = "output4",                                 # <-output folder it'll be saved to
  tax_id    = "3917",                                    #taxonomy ID fo cowpea
  genus     = "Vigna",
  species   = "unguiculata",
  goTable   = "go",
  packageName = "org.Vunguiculata.eg.db"
)
  
#Now install the packages.
install.packages("output4/org.Vunguiculata.eg.db", repos = NULL, type = "source")
#install.packages(file.path(getwd(), "output4/org.Vigna.unguiculata.eg.db_0.1.tar.gz"),
#                 repos = NULL, type = "source")
#install.packages("org.Vunguiculata.eg.db") 
library(org.Vunguiculata.eg.db) # this needs to then be moved over to the same folder your R packages are saved in. 


# Quick enrichment test

# example gene list - replace with your interesting genes. Don't do this manually like below, just load in a list form your DEGs for example.
geneList <- c("Vigun01g000100", "Vigun02g012345", "Vigun03g000800")

gsea_res <- gseGO(
  geneList     = geneList,
  OrgDb        = org.Vunguiculata.eg.db,
  keyType      = "ENTREZID",
  ont          = "BP",   # or "MF", "CC", "ALL"
  minGSSize    = 10,
  maxGSSize    = 500,
  pvalueCutoff = 0.05,
  verbose      = FALSE
)

#various visualizations
dotplot(gsea_res)
ridgeplot(gsea_res)
gseaplot2(gsea_res, geneSetID = 1)

gsea_simplified <- simplify(
  gsea_res,
  cutoff      = 0.7,
  by          = "p.adjust",
  select_fun  = min,
  measure     = "Wang"
)

dotplot(gsea_simplified)
ridgeplot(gsea_simplified)
gseaplot2(gsea_simplified, geneSetID = 1)










#Random shit
str(go_table)

go_table <- df_filtered2 %>%
  dplyr::select(gene_id = geneID, GO) %>%
  dplyr::filter(GO != "") %>%
  tidyr::separate_rows(GO, sep = "[ ]+") %>%
  dplyr::rename(go_id = GO) %>%
  dplyr::mutate(
    evidence = "IEA",
    ontology = vapply(go_id, function(x) {
      out <- Ontology(GOTERM[[x]])
      if (is.null(out)) NA_character_ else out
    }, FUN.VALUE = character(1))
  )

  
  str(gene_info)

gene2go <- gene_info %>%
  select(geneID, GO) %>%
  epl64;;filter(GO != "") %>%                 # remove empty GO entries
  separate_rows(GO, sep = "\\s+") %>%  # split multiple GO terms into separate rows
  distinct()                           # remove duplicates just in case

library(clusterProfiler)

enrich_res <- enricher(
  gene = your_gene_vector,   # your list of interesting genes
  TERM2GENE = gene2go
)
```


### Tips for building the GO term databases
---

For genomes (and thereby associated annotations) mined from phytozome, genes are annotated with KOG, KEGG, ENZYME, Pathway and the InterPro family of protein analysis tools (As specified in Phytozome). This tool in reference is likely using InterProScan, which relies strictly on known, conserved protein domains and families, meaning it cannot assign Gene Ontology (GO) terms to novel, species-specific, or poorly characterized sequences. Depending on how well-studied your organism is, domain-based annotation typically covers between 40% and 70% of the predicted proteome.

For coverage, the usual approach is to combine rather than replace. InterProScan is the natural complement to eggNOG-mapper: it's domain-based rather than orthology-based, and InterPro2GO will pick up GO terms for proteins where eggNOG found no usable ortholog. PANNZER2 is also worth trying, it's specifically built for GO prediction in non-model organisms. Take the union of the three and you'll usually close most of the gap.

For KEGG specifically, eggNOG's KO assignments are serviceable but BlastKOALA / GhostKOALA come directly from KEGG and generally do better. https://www.kegg.jp/blastkoala/

Since this is plants: if you have a reasonably close sequenced relative, orthology transfer often beats de novo annotation on coverage. Run OrthoFinder against Arabidopsis or rice and carry over the TAIR / RAP-DB annotations for confident one-to-one orthologs. Also have a look at Mercator4 / MapMan -- plant-specific functional bins, usually far more interpretable for plant biology than generic GO terms, and coverage on plant proteomes is good.

The one bias you can't engineer away: annotation transfer favours conserved genes, so lineage-specific and fast-evolving genes stay unannotated no matter which tool you use. If one of your modules happens to be enriched for exactly those, you will systematically undercall it. Better to state that as a limitation than to assume more tools will fix it.

### Actually running the GO Term analysis (https://www.biostars.org/p/9621297/)
---
That said, missing annotations matter less than you'd think, provided your background is consistent. Enrichment compares your module against a universe, so if both come from the same eggNOG output then unannotated genes are simply absent from both sides and the test is still valid. What genuinely breaks it is testing annotated module genes against a whole-genome background, because then you're comparing against genes that never had a chance to be annotated in the first place.

Two things to get right on the universe:

1. It should be the genes that have annotation, not all genes

2. It should be restricted to the genes that actually went into the WGCNA (i.e. after your expression filtering), not the full gene model set. Using the whole genome as background for a module test is probably a bigger source of false enrichment than your missing GO IDs.

Precision is the thing that actually bites. eggNOG-mapper and InterProScan are orthology and domain based and fairly conservative, PANNZER2 is looser by design. A union inherits the precision of its weakest member, and since your background comes out of the same pipeline that error lands on both sides of the test.

So rather than committing to one strategy up front, keep a record of which tool contributed each term, then rerun the enrichment on the eggNOG + InterProScan subset alone. Terms that survive both runs are solid. Terms that only show up in the union are being carried by the noisiest annotations, and that's worth a sentence in your methods either way.

Union is defensible, and the depth inconsistency is less of a problem than it looks. Enrichment tools propagate terms up the DAG anyway, so a specific term from InterProScan and a general one from eggNOG end up consistent once ancestors are filled in.
