#Load packages

library(VariantAnnotation)
library(GenomicFeatures)
library(Rsamtools)

#Read reference genome assembly

fa = open(FaFile("/nfs/roberts/scratch/pi_mmm289/ria7/Uta/genome/UCM_Usta_1_renamed_sorted.fasta")) 

#Read genome annotation

txdb=makeTxDbFromGFF(file="/nfs/roberts/scratch/pi_mmm289/ria7/Uta/genome/UCM_Usta_1.tidy.annotation.gff", format="gff")

#Read the vcf

vcf.object=VariantAnnotation::readVcf(file="/nfs/roberts/scratch/pi_mmm289/ria7/Uta/variants/Usta_plink.recode.vcf")

###Locate variants within coding regions

coding <- locateVariants(vcf.object, txdb,CodingVariants())
coding

##Annotate variants withing coding regions

effects = predictCoding(vcf.object, txdb, fa)

##How many variants are non-synonymous?

table(effects$CONSEQUENCE)

ns <- effects[effects$CONSEQUENCE == "nonsynonymous"]
head(ns)

id <- effects@ranges@NAMES
consequence <- effects$CONSEQUENCE
gene <- effects$GENEID

annotation <- as.data.frame(cbind(id, consequence, gene))

head(annotation)
write.table(annotation, file = "variants_annotation.txt", row.names = FALSE)


###Locate intergenic variants and mark those within 1000 bp from genes

region <- IntergenicVariants(upstream=1000, downstream=1000)

flanking <- locateVariants(vcf.object, txdb, region)

flanking

length(flanking$LOCATION)

exp_ranges <- rep(flanking, elementNROWS(flanking$PRECEDEID))

id <- exp_ranges@ranges@NAMES
preceed <- exp_ranges$PRECEDEID

annotation <- cbind(id, preceed)
head(annotation)

exp_ranges2 <- rep(flanking, elementNROWS(flanking$FOLLOWID))

write.table(annotation, file = "variants_promoter.txt", row.names = FALSE)

###Locate variants in 3UTR

three_utr <- locateVariants(vcf.object, txdb, ThreeUTRVariants())

three_utr

id <- three_utr@ranges@NAMES
gene <- three_utr$GENEID

annotation <- cbind(id, gene)
head(annotation)

write.table(annotation, file = "3utr.txt", row.names = FALSE)

###Locate variants in 5UTR

five_utr <- locateVariants(vcf.object, txdb, FiveUTRVariants())

five_utr

id <- five_utr@ranges@NAMES
gene <- five_utr$GENEID

annotation <- cbind(id, gene)
head(annotation)

write.table(annotation, file = "5utr.txt", row.names = FALSE)



###Locate intergenic variants and mark those within 1000 bp from genes

region <- PromoterVariants(upstream=1000, downstream=0)

promoter <- locateVariants(vcf.object, txdb, region)

id <- promoter@ranges@NAMES
gene <- promoter$GENEID
annotation <- cbind(id, gene)
head(annotation)

write.table(annotation, file = "variants_promoter.txt", row.names = FALSE)


splice <- locateVariants(vcf.object, txdb, SpliceSiteVariants())



#introns

gene_ranges <- genes(txdb)
exon_ranges <- exons(txdb)

in_gene <- vcf.object %over% gene_ranges
in_exon <- vcf.object %over% exon_ranges

is_intronic <- in_gene & !in_exon

rowRanges(vcf.object)$IS_INTRONIC <- is_intronic

gene_matches <- findOverlaps(vcf.object, gene_ranges, select = "first")
gene_ids <- names(gene_ranges)[gene_matches]
rowRanges(vcf.object)$GENEID <- gene_ids

id <- names(vcf.object@rowRanges)
intron <- vcf.object@rowRanges$IS_INTRONIC
gene <- vcf.object@rowRanges$GENEID
annotation <- cbind(id,intron,gene)
head(annotation)

write.table(annotation, file = "intron.txt", row.names = FALSE)
