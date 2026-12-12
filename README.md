# Phytophthora-cinnamomi-23ss04-genome-assembly-and-PRR-transcriptomics
Phytophthora cinnamomi is the primary causal agent of Phytophthora root rot in true fir (Abies spp.) Christmas trees. This study generated valuable genomic and transcriptomic knowledge base for the Abies-Phytophthora pathosystem. We assembled high quality genome of a highly aggressive isolate called 23ss04.

# QC on the ONT raw reads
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
## Quickmerge to merge all the denovo assemblies
The most contiguous de novo assembly was used as reference to merge other 3 de novo assemblies to produce the final draft assembly
```bash
merge_wrapper.py -hco 5.0 -c 1.5 -l 200000 -ml 5000 -q query_assembly.fa -r self_assembly.fa
```
# Scaffolding the draft assembly
```bash
ntLink scaffold gap_fill target=quickmerge.fasta reads=rata.corrected_minion.reads.fastq.gz k=32 w=250 overlap=True
```
# Polishing the assembly using short reads

## QC on Illumina short reads
Quality of raw reads were checked on FastQC and adapters were trimmed used trimmomatic
```bash
fastqc P-cinnamomi_S1_L001_R1_001.fastq -outdir ./FastQC
fastqc P-cinnamomi_S1_L001_R2_001.fastq -outdir ./FastQC

trimmomatic PE P-cinnamomi_S1_L001_R1_001.fastq.gz P-cinnamomi_S1_L001_R2_001.fastq.gz P-cinnamomi_S1_L001_R1_trimmed.paired.fastq.gz P-cinnamomi_S1_L001_R1_trimmed.unpaired.fastq.gz P-cinnamomi_S1_L001_R2_trimmed.paired.fastq.gz P-cinnamomi_S1_L001_R2_trimmed.unpaired.fastq.gz \
ILLUMINACLIP:$HOME/Trimmomatic-0.39/adapters/TruSeq3-PE.fa:2 SLIDINGWINDOW:1:10 MINLEN:25
```
## Polishing the assembly
FMLRC2 was used to polish the assembly using the short reads as evidence
```bash
fmlrc2 $HOME/indexing/comp_msbwt.npy \
$HOME/pcinn_assemblies/pcinn_assembly_ntLink.5rounds.fa \
pcinn_error_corrected_round5assembly.fa
```
## Post polishing scaffolding using ntLink for the final assembly
ntLink's minimizer based mapping was used for overlap detection, gap filling, and scaffolding the get the final assembly
```bash
ntLink scaffold gap_fill target=pcinn_error_corrected_round5assembly.fa reads=rata.corrected_minion.reads.fastq.gz k=32 w=250 overlap=True
```
## TE annotation
Earl Grey transposable elements annotation pipeline was used to build de novo repeat library with RepeatModeler2 and mask the repetitive sequences.
```bash
earlGrey -g 23ss04.fna -s phytophthoraCinnamomi -o /RE_23ss04 -t 16
```

# Differential Expression Analysis (DEA) of _P. cinnamomi_'s response to R and S host fir trees
## RNASeq reads mapped to masked 23ss04 genome assembly using HISAT2
```bash
hisat2-build masked_assembly.fa masked.Pc.index

for file in *_PcreadstR1.fastq.gz;
do
name=$(basename $file _PcreadstR1.fastq.gz);
hisat2 -p 12 --dta -x $HOME/HISAT2_alignment/masked.Pc.index \
-1 ${name}_PcreadstR1.fastq.gz -2 ${name}_PcreadsR2.fastq.gz \
-S $HOME/HISAT2_alignment/${name}_Pcreads.sam
done
```
## Count matrix was generated using featureCounts
```bash
eatureCounts \
  -T 8 \
  -p \
  -s 2 \
  -t exon \
  -g gene_id \
  -a /rsstu/users/j/jwhiteh2/USDA_EGP_2021_Whitehill_LMD/Pc_reads22/easel_filtered.gtf \
  -o De_2023.txt \
  *.sorted.bam
```


