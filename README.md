# Phytophthora-cinnamomi-23ss04-genome-assembly-and-PRR-transcriptomics
Phytophthora cinnamomi is the primary causal agent of Phytophthora root rot in true fir (Abies spp.) Christmas trees. This study generated valuable genomic and transcriptomic knowledge base for the Abies-Phytophthora pathosystem. We assembled high quality genome of a highly aggressive isolate called 23ss04.

# QC on the ONT and Illumina raw reads
## QC on Nanopore raw reads
The raw reads were analyzed and filtered on NanoPlot & NanoFilt respectively
```bash
NanoPlot --summary sequencing_summary_txt --N50 --loglength -o PRR_2021
gunzip -c minion_pass_fail.fastq.gz | NanoFilt -q 8 -l 1000 | gzip > filter_minion_reads.fastq.gz
```
# de novo error correction tool for erroneous long reads 
Ratatosk was used to improve the quality of ONT raw reads
```bash
Ratatosk correct -s short_reads.txt -l filter_minion_reads.fastq.gz \
-G -o rata2.corrected_minion.reads -v
```
