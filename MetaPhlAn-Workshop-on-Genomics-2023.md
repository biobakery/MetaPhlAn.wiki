
<h1>Welcome to the MetaPhlAn 4.0 tutorial</h1>

[MetaPhlAn](https://github.com/biobakery/MetaPhlAn/tree/master) is a tool for profiling the composition of microbial communities from metagenomic shotgun sequencing data.

- For information about installation and pre-requisites for MetaPhlAn 4.0, please see [the manual page](https://github.com/biobakery/MetaPhlAn/wiki/MetaPhlAn-4.0).

If you're using this tutorial as part of a workshop, or if you'd like to think about the algorithm and implementation details a bit, you'll occasionally see "discussion questions" at the end of tutorial sections, formatted like this:

----

-  **What is your quest?**
-  **What is your favorite color?**

----

  

<h2>Table of Contents</h2>

<!-- TOC -->
- [1. Creating taxonomic profiles](#1-creating-taxonomic-profiles)
  - [1.1 Input files](#11-input-files)
  - [1.2 Running a single FASTQ sample](#12-running-a-single-fastq-sample)
  - [1.3 MetaPhlAn output files](#13-metaphlan-output-files)
    - [1.3.1 Intermediate Bowtie 2 output](#131-intermediate-bowtie-2-output)
    - [1.3.1 The MetaPhlAn taxonomic profile](#131-the-metaphlan-taxonomic-profile)
  - [1.3 Re-profiling a sample using its bowtie2out file](#13-re-profiling-a-sample-using-its-bowtie2out-file)
  - [1.4 Profiling a sample using multiple cores](#14-profiling-a-sample-using-multiple-cores)
  - [1.5 Analyzing multiple samples](#15-analyzing-multiple-samples)
    - [1.5.1 Links to profile output files](#151-links-to-profile-output-files)
    - [1.5.2 Links to intermediate Bowtie 2 output files](#152-links-to-intermediate-bowtie-2-output-files)
  - [1.6 Merging MetaPhlAn profiles](#16-merging-metaphlan-profiles)
- [2. Visualizing taxonomic profiles](#2-visualizing-taxonomic-profiles)
  - [2.1 Create a taxon-by-sample heatmap with hclust2](#21-create-a-taxon-by-sample-heatmap-with-hclust2)
    - [2.1.1 Generate a species-only abundance table](#211-generate-a-species-only-abundance-table)
    - [2.1.2 Generate the heatmap](#212-generate-the-heatmap)
  - [2.2 Create a cladogram with GraPhlAn](#22-create-a-cladogram-with-graphlan)
  
<!-- /TOC -->

  

----

  

<h1>Overview</h1>

  
![metaphlan4_overview.png](https://huttenhower.sph.harvard.edu/wp-content/uploads/2022/10/metaphlan4_overview.png)

  

----

  

# 1. Creating taxonomic profiles

  

MetaPhlAn accepts as input short reads from a single shotgun metagenomic sequencing experiment and outputs the list of detected microbes and their relative abundances.
If you are running this tutorial as a part of short course, the metaphlan4 conda environment should be activated. Open a terminal and enter:
```
conda activate metaphlan4
```

  

## 1.1 Input files

  

MetaPhlAn accepts metagenomic sequence information in several formats, including `fastq`, `fasta`, `sam`, and `bowtie2out` (a MetaPhlAn-specific mapping summary).

  

To see all the input formats (and other arguments), type `metaphlan -h | less`. Use the arrow key to move up and down. Type `q` to quit back to the command prompt.

  

```

usage: metaphlan --input_type {fastq,fasta,bowtie2out,sam} [--force]
[--bowtie2db METAPHLAN_BOWTIE2_DB] [-x INDEX]
[--bt2_ps BowTie2 presets] [--bowtie2_exe BOWTIE2_EXE]
[--bowtie2_build BOWTIE2_BUILD] [--bowtie2out FILE_NAME]
[--min_mapq_val MIN_MAPQ_VAL] [--no_map] [--tmp_dir]
[--tax_lev TAXONOMIC_LEVEL] [--min_cu_len]
[--min_alignment_len] [--add_viruses] [--ignore_eukaryotes]
[--ignore_bacteria] [--ignore_archaea] [--ignore_ksgbs]
[--ignore_usgbs] [--stat_q] [--perc_nonzero]
[--ignore_markers IGNORE_MARKERS] [--avoid_disqm] [--stat]
[-t ANALYSIS TYPE] [--nreads NUMBER_OF_READS]
[--pres_th PRESENCE_THRESHOLD] [--clade] [--min_ab]
[-o output file] [--sample_id_key name]
[--use_group_representative] [--sample_id value]
[-s sam_output_file] [--legacy-output] [--CAMI_format_output]
[--unclassified_estimation] [--mpa3] [--biom biom_output]
[--mdelim mdelim] [--nproc N] [--subsampling SUBSAMPLING]
[--subsampling_seed SUBSAMPLING_SEED] [--install] [--offline]
[--force_download] [--read_min_len READ_MIN_LEN] [-v] [-h]

[INPUT_FILE] [OUTPUT_FILE]  

DESCRIPTION: MetaPhlAn version 4.0.6 (1 Mar 2023): [META]genomic [PH]y[L]ogenetic [AN]alysis for metagenomic taxonomic profiling.

  

AUTHORS: Aitor Blanco-Miguez (aitor.blancomiguez@unitn.it), Francesco Beghini (francesco.beghini@unitn.it), Nicola Segata (nicola.segata@unitn.it), Duy Tin Truong, Francesco Asnicar (f.asnicar@unitn.it).

```

  

----

-  **Which command line arguments are required?**
-  **Which optional command line arguments seem most important or most commonly used?**

----

  

For the purpose of this tutorial, we will use the following set of six human metagenomes from the Human Microbiome Project (HMP) which have been downsampled for rapid analysis:

- [SRS014476-Supragingival_plaque.fasta.gz](https://github.com/biobakery/MetaPhlAn/releases/download/4.0.2/SRS014476-Supragingival_plaque.fasta.gz)
- [SRS014494-Posterior_fornix.fasta.gz](https://github.com/biobakery/MetaPhlAn/releases/download/4.0.2/SRS014494-Posterior_fornix.fasta.gz)
- [SRS014459-Stool.fasta.gz](https://github.com/biobakery/MetaPhlAn/releases/download/4.0.2/SRS014459-Stool.fasta.gz)
- [SRS014464-Anterior_nares.fasta.gz](https://github.com/biobakery/MetaPhlAn/releases/download/4.0.2/SRS014464-Anterior_nares.fasta.gz)
- [SRS014470-Tongue_dorsum.fasta.gz](https://github.com/biobakery/MetaPhlAn/releases/download/4.0.2/SRS014470-Tongue_dorsum.fasta.gz)
- [SRS014472-Buccal_mucosa.fasta.gz](https://github.com/biobakery/MetaPhlAn/releases/download/4.0.2/SRS014472-Buccal_mucosa.fasta.gz)

  

The original files, and many others, can be downloaded from the [HMP DACC](http://hmpdacc.org/HMASM/).

  

-  **If you are running this tutorial as a part of short course**, the input files have been pre-downloaded. Open a terminal and enter:

  
```
    cd ~/workshop_materials/metaphlan/MetaPhlAn_tutorial
```
   

- Use the `ls` command to check if the files have been correctly copied/downloaded.

  

- We are now ready to run MetaPhlAn. Please proceed to [**the next section of the tutorial**](#12-running-a-single-fastq-sample).

  

----

  

-  **IF you're running this tutorial locally (your PC/laptop)**, make a new folder in your current working directory with `mkdir` and access it with `cd`. Use this folder for all MetaPhlAn analyses in this tutorial.

  
```
    mkdir metaphlan_analysis
    cd metaphlan_analysis
```
  

- Click on the links above to download each HMP file. **NOTE** that if you are using the Google Chrome browser, it may automatically decompress (gunzip) the gzip-ed files. The files should download to your default `Downloads/` folder location.
Copy the files from `Downloads/` to your `metaphlan_analysis/` folder:

  
```
    cp ~/Downloads/SRS*.fasta.gz .
```
  

- Alternatively, you can use the `curl` or `wget` programs on MacOS / Linux to download each file directly into the folder you created. Confirm that you are working in the `metaphlan_analysis/` folder with `pwd`. Right click on each link, choose "Copy Link Address" (or equivalent), and in a terminal type:

```  
    curl -LO $LINK (OR) wget $LINK
```
  

- Where `$LINK` is the link you copied to your clipboard.

  

- Use the `ls` command to verify that the files have been correctly copied/downloaded. Each should be about 700 Kb. We are now ready to run MetaPhlAn.

  

----

-  **If you're familiar with the command line and file structure, does it matter where you place MetaPhlAn's input files, or where you run it from?**
-  **What about these input files might make them particularly appropriate for a short demonstration?**

----

  

## 1.2 Running a single FASTQ sample

  

Here is a minimal command for profiling a single metagenome with MetaPhlAn (using the first downsampled HMP file described above as an input):

  

```

metaphlan SRS014476-Supragingival_plaque.fasta.gz --input_type fasta > SRS014476-Supragingival_plaque_profile.txt

```

  

(**NOTE:**  _If this is your first time running MetaPhlAn, the first step in this process involves MetaPhlAn downloading, decompressing, and indexing its marker gene database. This process may take ~30 minutes - depending in part on your download speed - but only needs to be performed once._)

  

----

  

## 1.3 MetaPhlAn output files

Running MetaPhlAn following the example in the prior section will create two output files. Check what files have been created with `ls`.

### 1.3.1 Intermediate Bowtie 2 output

[SRS014476-Supragingival_plaque.fasta.gz.bowtie2out.txt](https://github.com/biobakery/MetaPhlAn/releases/download/4.0.2/SRS014476-Supragingival_plaque.fasta.gz.bowtie2out.txt)

  

This file contains a reduced representation of the (intermediate) mapping results of your sequencing reads to MetaPhlAn's marker gene sequences. Alignments are listed one-per-line in tab-separated columns of `Read ID` and `Marker Gene ID`. Inspect the file by executing:

  
```

less -S SRS014476-Supragingival_plaque.fasta.gz.bowtie2out.txt

```

  

Which yields:

  

```

HWUSI-EAS1568_102539179:1:100:10005:18658/1__1.36 SGB17007__EJPKBJHC_00387
HWUSI-EAS1568_102539179:1:100:10006:17495/1__1.42 SGB3587__IFDGDFGG_01954
HWUSI-EAS1568_102539179:1:100:10001:9884/1__1.14 VDB|0021-0089-0-001A|M364-c1468-c0-c0
HWUSI-EAS1568_102539179:1:100:10007:7282/1__1.50 SGB9649__MBDCNBIP_00545
HWUSI-EAS1568_102539179:1:100:10015:15592/1__1.105 SGB6007__DMIBLHOP_01812
HWUSI-EAS1568_102539179:1:100:10011:4213/1__1.77 SGB13164__JJAHKINA_02689
HWUSI-EAS1568_102539179:1:100:10011:6241/1__1.79 SGB15899__EPOCILCF_00254
HWUSI-EAS1568_102539179:1:100:10024:13157/1__1.141 SGB17007__JLLALEFD_00731
HWUSI-EAS1568_102539179:1:100:10039:19275/1__1.235 SGB8245__BGGHHABG_00674
HWUSI-EAS1568_102539179:1:100:10042:11703/1__1.260 SGB1457__GJPMNFFK_00117

```

  

----

-  **What do the parts of the read identifiers in the 1st column indicate?**
-  **What do the parts of the gene identifiers in the 2nd column indicate?**

----

  

### 1.3.1 The MetaPhlAn taxonomic profile

[SRS014476-Supragingival_plaque_profile.txt](https://github.com/biobakery/MetaPhlAn/releases/download/4.0.2/SRS014476-Supragingival_plaque_profile.txt)

  

This file contains the final computed taxon abundances. Taxon abundances are listed one clade per line, tab-separated from the clade's relative abundance in %:

  

```

less -S SRS014476-Supragingival_plaque_profile.txt

```

 
Which yields:
```

[1] # DATABASE VERSION
[2] # COMMAND EXECUTED
[3] # 19048 reads processed
[4] # SampleID Metaphlan_Analysis
[5] # clade_name NCBI_tax_id relative_abundance additional_species
k__Bacteria 2 100.0
k__Bacteria|p__Actinobacteria 2|201174 94.8922
k__Bacteria|p__Proteobacteria 2|1224 5.1078
k__Bacteria|p__Actinobacteria|c__Actinobacteria 2|201174|1760 94.8922
k__Bacteria|p__Proteobacteria|c__Betaproteobacteria 2|1224|28216 5.1078
...

```

  

The file has a five line header (lines beginning with `#`). We've added `[i]`s (line numbers) to the header text above to help call out their roles more clearly.

  

-  `[1]`: Indicates the version of the marker gene database that MetaPhlAn used in this run. There are currently ~1.1M unique clade-specific marker genes identified from ~100k reference genomes (~99,500 bacterial and archaeal and ~500 eukaryotic) included in the database.
-  `[2]`: Provides a copy of the command that was run to produce this profile. This includes the path to the MetaPhlAn executable, the input file that was analyzed, and any custom parameters that were configured.
-  `[3]`: Indicates the number of sample reads processed.
-  `[4]`: Lists your sample name.
-  `[5]`: Provides column headers from the profile data that follows.

  

More specifically, `[5]` includes four headers to be familiar with:

  

-  `clade_name`: The taxonomic lineage of the taxon reported on this line, ranging from Kingdom (e.g. Bacteria/Archaea) to species genome bin (SGB). Taxon names are prefixed to help indicate their rank: `Kingdom: k__`, `Phylum: p__`, `Class: c__`, `Order: o__`, `Family: f__`, `Genus: g__`, `Species: s__`, and `SGB: t__`. We'll examine these more closely below.

-  `NCBI_tax_id`: The NCBI-equivalent taxon IDs of the named taxa from `clade_name`.

-  `relative_abundance`: The taxon's relative abundance in %. Since typical shotgun-sequencing-based taxonomic profile is relative (i.e. it does not provide absolute cell counts), clades are hierarchically summed. Each taxonomic level will sum to 100%. That is, the sum of all kingdom-level clades is 100%, the sum of all phylum-level clades is 100%, and so forth.

-  `additional_species`: Additional species names for cases where the metagenome profile contains clades that represent multiple species. The species listed in column 1 is the representative species in such cases.

  

Let's use `grep` to zoom in on a more specific example, the taxonomic lineage of the first species in the file:

  

```

grep s__ SRS014476-Supragingival_plaque_profile.txt | head -1 | cut -f1 | sed 's/|/\n/g'

```

(**Command explained:**  _`grep s__` isolates species-resolved lineages; which are "piped" with `|` to `head -1`, which extracts just the first species; `cut -f1` extracts just the first column value - taxonomy; and the `sed` command replaces the `|`s in the lineage with newlines._)

  

This yields the taxonomy of the microbe _C. matruchotii_:

  

```

k__Bacteria
p__Actinobacteria
c__Actinobacteria
o__Corynebacteriales
f__Corynebacteriaceae
g__Corynebacterium
s__Corynebacterium_matruchotii

```

  

As an additional experiment, let's verify that the sum of all taxonomic _orders'_ abundances is 100%:

  

```

grep o__ SRS014476-Supragingival_plaque_profile.txt | grep -v f__ | cut -f1,3

```

(**Command explained:**  _`grep o__` isolates order-resolved lineages while `grep -v f__` removes family-resolved lineages, leaving orders as the most specific taxa; `cut -f 1,3` then isolates the taxonomy column and the relative abundance column._)

  

Which yields:

  

```

k__Bacteria|p__Actinobacteria|c__Actinobacteria|o__Corynebacteriales 53.56955
k__Bacteria|p__Actinobacteria|c__Actinobacteria|o__Micrococcales 40.15913
k__Bacteria|p__Proteobacteria|c__Betaproteobacteria|o__Burkholderiales 5.1078
k__Bacteria|p__Actinobacteria|c__Actinobacteria|o__Actinomycetales 1.16352

```

  

This looks good by visual inspection! We can modify the command above to verify the sum at other taxonomic levels, e.g. species:

  

```

grep s__ SRS014476-Supragingival_plaque_profile.txt | grep -v t__ | cut -f1,3 | sed "s/.*|//g"

```

  

(**Command explained:**  _This command adds an additional call to `sed` to remove the taxonomy up to the species prefix, which helps to make the output a little easier to read._)

  

Which yields:

  

```

s__Corynebacterium_matruchotii 53.56955
s__Rothia_dentocariosa 40.15913
s__Lautropia_dentalis 5.1078
s__Actinomyces_SGB15893 1.16352

```

  

----

-  **Since the per-clade abundance output file is already normalized, you never need to sum-normalize these relative abundances. However, if you tried to, what would the sum of all clades' relative abundances be?**

-  **Why do the four species extracted above have the same relative abundances as the four orders extracted with the previous command?** (_Hint: remove the `sed` command from the species version to see their full taxonomic lineages._)

  

----

  

## 1.3 Re-profiling a sample using its bowtie2out file

  

When re-analyzing a sample (e.g. using different MetaPhlAn options), it is preferable to start from the sample's `.bowtie2out.txt` file. This allows you to skip the time-consuming step of mapping the sample's reads to the marker gene database, making the re-analysis much faster.

  

Let's explore this option by deleting the profile we created above and then regenerating it, this time starting from the `.bowtie2out.txt` file.

  

```

rm -f SRS014476-Supragingival_plaque_profile.txt

```

  

Note that we will need to change the `--input_type` argument from our original command since we are not starting from raw reads:

  

```

metaphlan SRS014476-Supragingival_plaque.fasta.gz.bowtie2out.txt --input_type bowtie2out > SRS014476-Supragingival_plaque_profile.txt

```

  

This command should finish notably faster than the original run (which was already fast). Verify that the regenerated profile matches the one produced directly from the sample's `fastq` file (e.g. by extracting and examining species-level abundances using the `grep` commands introduced in the previous section).

  

----

  

## 1.4 Profiling a sample using multiple cores

  

MetaPhlAn can take advantage of multiple cores using the `nproc` flag. Let's profile one of the other HMP samples, again starting from raw reads, this time using 4 cores during the read-mapping stage:

  

```

metaphlan SRS014459-Stool.fasta.gz --input_type fasta --nproc 4 > SRS014459-Stool_profile.txt

```

  

(**Note:**  _`nproc` is used by bowtie2 which processes 10K reads per second per thread. Since we have a very small number of reads in this demo, the difference in speed up is negligible._)

  

----

  

## 1.5 Analyzing multiple samples

  

Each MetaPhlAn execution processes exactly one sample, but the resulting single-sample analyses can easily be combined into an abundance table spanning multiple samples. Let's finish the last four samples from the input files tutorial section:

  

```

metaphlan SRS014464-Anterior_nares.fasta.gz --input_type fasta --nproc 4 > SRS014464-Anterior_nares_profile.txt
metaphlan SRS014470-Tongue_dorsum.fasta.gz --input_type fasta --nproc 4 > SRS014470-Tongue_dorsum_profile.txt
metaphlan SRS014472-Buccal_mucosa.fasta.gz --input_type fasta --nproc 4 > SRS014472-Buccal_mucosa_profile.txt
metaphlan SRS014494-Posterior_fornix.fasta.gz --input_type fasta --nproc 4 > SRS014494-Posterior_fornix_profile.txt

```

  

Alternatively, if you are familiar with shell syntax, you can loop over all input files (make sure you have deleted previously generated Bowtie 2 output files to prevent errors):

  

```

for i in SRS*.fasta.gz; do metaphlan $i --input_type fasta --force --nproc 4 > ${i%.fasta.gz}_profile.txt; done

```

Either way, you will now have a complete set of six profile output files and six intermediate mapping files. If you'd like to skip this step to speed things up, the 12 demo file outputs can be downloaded from the following links (right-click on the link and pick "Save Link as..." or click on the link and then right-click on the preview page and select "Save Page as...", or copy the URL to download on a server).

  

-  **If you are running this tutorial as part of a short course**, the Bowtie 2 output files and profile files are in the `output/` folder. To copy them to the current directory execute:

  

```

cp output/*_profile.txt .

```

You can now proceed to [the next section of the tutorial](https://github.com/biobakery/MetaPhlAn/wiki/MetaPhlAn-Workshop-on-Genomics-2023/#12-running-a-single-fastq-sample)  


### 1.5.1 Links to profile output files


- [SRS014459-Stool_profile.txt](https://github.com/biobakery/MetaPhlAn/releases/download/4.0.2/SRS014459-Stool_profile.txt)
- [SRS014464-Anterior_nares_profile.txt](https://github.com/biobakery/MetaPhlAn/releases/download/4.0.2/SRS014464-Anterior_nares_profile.txt)
- [SRS014470-Tongue_dorsum_profile.txt](https://github.com/biobakery/MetaPhlAn/releases/download/4.0.2/SRS014470-Tongue_dorsum_profile.txt)
- [SRS014472-Buccal_mucosa_profile.txt](https://github.com/biobakery/MetaPhlAn/releases/download/4.0.2/SRS014472-Buccal_mucosa_profile.txt)
- [SRS014476-Supragingival_plaque_profile.txt](https://github.com/biobakery/MetaPhlAn/releases/download/4.0.2/SRS014476-Supragingival_plaque_profile.txt)
- [SRS014494-Posterior_fornix_profile.txt](https://github.com/biobakery/MetaPhlAn/releases/download/4.0.2/SRS014494-Posterior_fornix_profile.txt)

  

### 1.5.2 Links to intermediate Bowtie 2 output files

- [SRS014459-Stool.fasta.gz.bowtie2out.txt](https://github.com/biobakery/MetaPhlAn/releases/download/4.0.2/SRS014459-Stool.fasta.gz.bowtie2out.txt)
- [SRS014464-Anterior_nares.fasta.gz.bowtie2out.txt](https://github.com/biobakery/MetaPhlAn/releases/download/4.0.2/SRS014464-Anterior_nares.fasta.gz.bowtie2out.txt)
- [SRS014470-Tongue_dorsum.fasta.gz.bowtie2out.txt](https://github.com/biobakery/MetaPhlAn/releases/download/4.0.2/SRS014470-Tongue_dorsum.fasta.gz.bowtie2out.txt)
- [SRS014472-Buccal_mucosa.fasta.gz.bowtie2out.txt](https://github.com/biobakery/MetaPhlAn/releases/download/4.0.2/SRS014472-Buccal_mucosa.fasta.gz.bowtie2out.txt)
- [SRS014476-Supragingival_plaque.fasta.gz.bowtie2out.txt](https://github.com/biobakery/MetaPhlAn/releases/download/4.0.2/SRS014476-Supragingival_plaque.fasta.gz.bowtie2out.txt)
- [SRS014494-Posterior_fornix.fasta.gz.bowtie2out.txt](https://github.com/biobakery/MetaPhlAn/releases/download/4.0.2/SRS014494-Posterior_fornix.fasta.gz.bowtie2out.txt)

----

  

## 1.6 Merging MetaPhlAn profiles

  

Finally, the MetaPhlAn distribution includes a utility script that will create a single tab-delimited table from a set of sample-specific abundance profiles (isolating the sample names, feature taxonomies, and relative abundances):

  

```

merge_metaphlan_tables.py *_profile.txt > merged_abundance_table.txt

```

  

You can also download the merged table from here:

- [merged_abundance_table.txt](https://github.com/biobakery/MetaPhlAn/releases/download/4.0.2/merged_abundance_table.txt)

  

This table can be opened as a spreadsheet (using a program like Excel), any gene expression analysis program, `less` (example below), or visualized graphically as per subsequent tutorial sections:

  

```

less -S merged_abundance_table.txt

```

  

The first few lines look like:

  

```

#mpa_vJan21_CHOCOPhlAnSGB_202103

clade_name SRS014459-Stool SRS014464-Anterior_nares SRS014470-Tongue_dorsum SRS014472-Buccal_mucosa SRS014476-Supragingival_plaque SRS014494-Posterior_fornix

k__Bacteria 100.0 100.0 100.0 100.0 100.0 100.0
k__Bacteria|p__Bacteroidetes 85.78146 0.0 25.15934 0.0 0.0 0.0
k__Bacteria|p__Firmicutes 14.21854 4.52305 53.98202 74.95835 0.0 100.0
k__Bacteria|p__Bacteroidetes|c__Bacteroidia 85.78146 0.0 25.15934 0.0 0.0 0.0
k__Bacteria|p__Firmicutes|c__Clostridia 14.21854 0.0 0.0 0.0 0.0 0.0
k__Bacteria|p__Bacteroidetes|c__Bacteroidia|o__Bacteroidales 85.78146 0.0 25.15934 0.0 0.0 0.0
k__Bacteria|p__Firmicutes|c__Clostridia|o__Clostridiales 14.21854 0.0 0.0 0.0 0.0 0.0

```

  

----

-  **How might you convert these relative abundance measures to pseudo-RPKs that are sensitive to each sample's read depth?**

-  **In what important ways does analysis of a relative abundance table differ from that of a gene expression (microarray or RNA-seq) transcript table? In what ways are they similar?**

-  **Under what circumstances is this tab-delimited text data format particularly efficient or inefficient? Is this likely to be a problem for species-level taxonomic profiles?**

  

----

  

# 2. Visualizing taxonomic profiles

  

## 2.1 Create a taxon-by-sample heatmap with hclust2

  

A heatmap is one way to visualize tabular abundance results such as those from MetaPhlAn. The plotting tool we'll use here, `hclust2`, is a convenience script that can show any, some, or all of the microbes or samples in a MetaPhlAn table. In this tutorial we will plot the heatmap for all of the samples.

  

**If you're using this tutorial from the** [bioBakery VM](https://bitbucket.org/biobakery/biobakery) **(locally or on the cloud), hclust2 is already installed!** Otherwise, you can install hclust2 and other bioBakery tools automatically with [Conda](https://docs.conda.io/en/latest/). :

  

```

conda install -c biobakery hclust2

```

  

This will install hclust2 and all of its dependencies.

  

### 2.1.1 Generate a species-only abundance table

Run the following command to create a species only abundance table, providing the abundance table ([merged_abundance_table.txt](https://github.com/biobakery/MetaPhlAn/releases/download/4.0.2/merged_abundance_table.txt)) created in prior tutorial steps as the first file argument in the chain:

  

```

grep -E "s__|clade" merged_abundance_table.txt \
| grep -v "t__" \
| sed "s/^.*|//g" \
| sed "s/clade_name/body_site/g" \
| sed "s/SRS[0-9]*-//g" \
> merged_abundance_table_species.txt

```

  

(**Command explained:**  _The initial `grep` command is isolating the header row, which matches `clade`, or any species-resolved row containing `s__`; the second `grep` command then excludes rows that are also resolved to the SGB level, matching `t__`; the first `sed` command removes everything up to the `s__` prefix from the species' taxonomies; the second `sed` command simply replaces the description of the samples with "body site"; and the final `sed` command simplifies the sample names._)

  
The new abundance table ([merged_abundance_table_species.txt](https://github.com/biobakery/MetaPhlAn/releases/download/4.0.2/merged_abundance_table_species.txt)) will contain only the species abundances with just the species names as the row headers (instead of their full taxonomy) and just the body site names as the column headers (removing the specific `SRS` sample numbers).

  

The first few lines of the file will look like:

  

```

body_site Stool Anterior_nares Tongue_dorsum Buccal_mucosa Supragingival_plaque Posterior_fornix

s__Phocaeicola_vulgatus 51.09729 0.0 0.0 0.0 0.0 0.0
s__Parabacteroides_distasonis 32.33775 0.0 0.0 0.0 0.0 0.0
s__Eubacterium_rectale 14.21854 0.0 0.0 0.0 0.0 0.0
s__Alistipes_putredinis 2.34642 0.0 0.0 0.0 0.0 0.0
s__Moraxella_nonliquefaciens 0.0 72.59645 0.0 0.0 0.0 0.0
s__Corynebacterium_pseudodiphtheriticum 0.0 22.88049 0.0 0.0 0.0 0.0
s__Dolosigranulum_pigrum 0.0 4.52305 0.0 0.0 0.0 0.0
s__Veillonella_dispar 0.0 0.0 49.51508 0.0 0.0 0.0
s__Prevotella_histicola 0.0 0.0 22.95727 0.0 0.0 0.0

```

  

----

-  **Why is it useful to visualize (and particularly to cluster) only the "tips" of the taxonomic tree?**

----

  

### 2.1.2 Generate the heatmap

  

Next generate the species only heatmap by running the following command:

  

```

hclust2.py \
-i merged_abundance_table_species.txt \
-o metaphlan4_abundance_heatmap_species.png \
--f_dist_f braycurtis \
--s_dist_f braycurtis \
--cell_aspect_ratio 0.5 \
--log_scale \
--flabel_size 10 --slabel_size 10 \
--max_flabel_len 100 --max_slabel_len 100 \
--minv 0.1 \
--dpi 300

```

  

We have only 21 microbes in this demo file but typically, for ease of viewing, one can show the top 25 species using the `--ftop 25` argument. This command 1) uses Bray-Curtis as the distance measure both between samples (s) and between features (f) (i.e. species), 2) sets the ratio between the width/height of cells to 0.5, 3) uses a log scale for assigning heatmap colors, 4) sets the sample and feature label size to 10, 5) sets the max sample and feature label length to 100, 6) selects the minimum value to display as 0.1, and 7) selects an image resolution of 300 (in that order!). You can learn more about these options by executing `hclust2.py --help`.

  

Open the resulting heatmap ([metaphlan4_abundance_heatmap_species.png](https://huttenhower.sph.harvard.edu/wp-content/uploads/2022/10/metaphlan4_abundance_heatmap_species.png)) to take a look. If you generated it on your local computer, just double click. If you're using a server with just a terminal interface, you might have to transfer the file locally first using a tool like `scp`. If you're using a server with a graphical interface, you can open the file using a command like `see abundance_heatmap_species.png`). Using any of these methods, the results should look like:

  

![metaphlan4_abundance_heatmap_species.png](https://huttenhower.sph.harvard.edu/wp-content/uploads/2022/10/metaphlan4_abundance_heatmap_species.png)

  

Notice that due to the very large differences between body site communities in the human microbiome, we can still easily see site-specific species despite the small demonstration input files (each is subsampled to only 10,000 reads for efficiency).

  

----

-  **Which microbes are most abundant at each body site in these demonstration data?**
-  **Under what circumstances is log-scaling the heatmap abundance colors good? When might it be bad (i.e. visually deceptive)?**

----