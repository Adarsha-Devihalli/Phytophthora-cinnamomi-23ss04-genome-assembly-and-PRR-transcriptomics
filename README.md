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
# De novo genome assembly on multiple assembly platforms
## Flye
```bash
flye --nano-raw $HOME/filter_minion_reads.fastq.gz --out-dir out_flyeminionseq2 --threads 30
```
## Raven
```bash
raven -t 30 filter_minion_reads.fastq.gz --graphical-fragment-assembly pcinn_raven.gfa > pcinn_raven.fasta
```
## Smartdenovo
```bash
perl smartdenovo_env/bin/smartdenovo.pl -p smart.rata.assembly \
-c 1 rata.corrected_minion.reads.fastq.gz > smart.rata.assembly.mak \
make -f smart.rata.assembly.mak
```
## Necat -> purgehaplotigs
```bash
perl necat_env/share/necat-0.0.1_update20200803-4/bin/necat.pl assemble pcinn_config.txt

purge_haplotigs purge -g $HOME/necat/pcinn/6-bridge_contigs/bridged_contigs.fasta \
-c coverage_stats.csv
```
