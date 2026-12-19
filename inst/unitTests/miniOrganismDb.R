## Helper for the unit tests: a small OrganismDb with the same graph as
## Homo.sapiens (GO.db <-> org.Hs.eg.db <-> TxDb), but whose TxDb only
## holds the transcripts of a few dozen genes.
##
## Whole-genome range queries (exons(), cdsBy(), extractTranscriptSeqs(),
## asGFF(), ...) against the full Homo.sapiens TxDb need several GB of
## RAM, enough to get build machines' test runs killed. Range-based
## tests use this object instead.
##
## Source this file from a test file; .miniOrganismDb() builds the object
## once per R session.

.MINI_ODB_CACHE <- new.env(parent=emptyenv())

## Genes covered:
##  - Entrez 1 (A1BG), 10 (NAT2), 100 (ADA): used by several tests
##  - genes overlapping chr11:107.8-108.4 Mb (ACAT1, NPAT, ATM, ...):
##    used by test_selectByRanges
##  - genes overlapping chr21:33-34 Mb: a contiguous slice of genome
.miniGeneIds <- function(txdb) {
    regions <- GenomicRanges::GRanges(c("chr11", "chr21"),
        IRanges::IRanges(c(107800000, 33000000), c(108400000, 34000000)))
    ids <- c("1", "10", "100")
    for (i in seq_along(regions)) {
        chr <- as.character(GenomicRanges::seqnames(regions)[i])
        tx <- GenomicFeatures::transcripts(txdb, columns="gene_id",
                                           filter=list(tx_chrom=chr))
        tx <- IRanges::subsetByOverlaps(tx, regions[i])
        ids <- c(ids, unlist(tx$gene_id, use.names=FALSE))
    }
    unique(ids[!is.na(ids)])
}

.buildMiniTxDb <- function(txdb, file) {
    gene_ids <- .miniGeneIds(txdb)
    cols <- c("TXID", "TXNAME", "TXCHROM", "TXSTRAND", "TXSTART", "TXEND",
              "EXONID", "EXONRANK", "EXONSTART", "EXONEND",
              "CDSSTART", "CDSEND")
    tab <- suppressMessages(AnnotationDbi::select(txdb, keys=gene_ids,
                                                  columns=cols,
                                                  keytype="GENEID"))
    tab <- tab[!is.na(tab$TXID), ]
    transcripts <- unique(data.frame(
        tx_id=tab$TXID, tx_name=tab$TXNAME, tx_chrom=tab$TXCHROM,
        tx_strand=tab$TXSTRAND, tx_start=tab$TXSTART, tx_end=tab$TXEND))
    splicings <- unique(data.frame(
        tx_id=tab$TXID, exon_rank=tab$EXONRANK, exon_id=tab$EXONID,
        exon_start=tab$EXONSTART, exon_end=tab$EXONEND,
        cds_start=tab$CDSSTART, cds_end=tab$CDSEND))
    genes <- unique(data.frame(tx_id=tab$TXID, gene_id=tab$GENEID))
    si <- .miniSeqinfo(txdb)
    chrominfo <- data.frame(chrom=si$name, length=si$length,
                            is_circular=si$circ)
    md <- AnnotationDbi::metadata(txdb)
    keep <- c("Data source", "Genome", "Organism", "Taxonomy ID",
              "UCSC Table", "Resource URL", "Type of Gene ID")
    md <- md[md$name %in% keep, c("name", "value")]
    md <- rbind(md, data.frame(name="Note",
        value="OrganismDbi unit-test subset of the Homo.sapiens TxDb"))
    mini <- suppressWarnings(suppressMessages(txdbmaker::makeTxDb(
        transcripts, splicings, genes=genes, chrominfo=chrominfo,
        metadata=md)))
    AnnotationDbi::saveDb(mini, file=file)
    file
}

## seqinfo of the full TxDb as plain vectors (all chromosomes are kept)
.miniSeqinfo <- function(txdb) {
    si <- seqinfo(txdb)
    list(name=seqnames(si), length=seqlengths(si),
         circ=ifelse(is.na(isCircular(si)), FALSE, isCircular(si)))
}

.miniOrganismDb <- function() {
    if (!is.null(.MINI_ODB_CACHE$odb))
        return(.MINI_ODB_CACHE$odb)
    suppressPackageStartupMessages(library(Homo.sapiens))
    full <- OrganismDbi:::.getTxDb(Homo.sapiens)
    file <- .buildMiniTxDb(full, tempfile(fileext=".sqlite"))
    gd <- OrganismDbi:::.mungeGraphData(list(
        join1=c(GO.db="GOID", org.Hs.eg.db="GO"),
        join2=c(org.Hs.eg.db="ENTREZID", TxDb.Hsapiens.mini="GENEID")))
    resources <- c(GO.db="", org.Hs.eg.db="", TxDb.Hsapiens.mini=file)
    odb <- OrganismDbi:::OrganismDb(graphInfo=list(graphData=gd,
                                                   resources=resources))
    .MINI_ODB_CACHE$odb <- odb
    odb
}
