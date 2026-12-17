#unzip ago2 data
for i in $(ls *.fastq.gz); do echo $i; si=${i/_L001-ds*/}; /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch  "gzip -dk $i"; done

#Download dcr2 and wt data
SRR24223885	dcr2_sRNA_rep1
SRR24223884	dcr2_sRNA_rep2
SRR24223887	wXD1_sRNA_rep1
SRR24223886	wXD1_sRNA_rep2

#trim the adapter
module load cutadapt/4.1
for i in $(ls *.fastq); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "cutadapt -a AGATCGGAAGAGCACACGTCT  --discard-untrimmed -m 15 --trimmed-only --overlap 12 -o ${i/.fastq/.trimmed} $i  1> $i.txt"; done

#remove 4N+4N and anything <18nt and convert to fasta
for i in $(find . -maxdepth 1 -name "*.trimmed"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "awk '(NR%4==1){name=substr(\$1,2);getline;if(length(\$1)>=26){ print \">\"name; print substr (\$1,5,length (\$1)-8)}}' $i > $i.fa" ; done 

#remove rRNA using dmel and dsim rRNA from Silva database
module load bowtie/1.3.1
for i in $(ls *.trimmed.fa); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "bowtie -f --un $i.x_filter_1mm -k 1 -v 1 /projects/rps/cgsb/gainetdinov/ig/lai/genomes/rRNA/dsim_dmel_rRNA $i > /dev/null" ; done 

#convert back to fastq
for i in $(find . -maxdepth 1 -name "*.x_filter_1mm"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(FNR%2==1){if(substr(\$1,2,1)==\"@\"){name=substr(\$1,2)}else{name=\"@\"substr(\$1,2)};getline;l=length(\$1) ;if(l>=18){print name; print; print \"+\";for (i=1;i<=l;i++){printf(\"A\")};printf(\"\n\")}}' $i > $i.fq" ; done 

#align with up to 3 tailed nts. Output columns mean the following:
#1-templated smallRNA seq
#2-read count
#3-number of non-templated nucleotides
module load bowtie/1.3.1
for i in $(ls *.x_filter_1mm.fq); do  /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(FNR%4==2){a[toupper(\$1)]++}END{for (i in a){print \">\"i\"-\"a[i];print i}}' $i > $i.collapsed.fa; bowtie -f -k 1 --un $i.un -v 0 /projects/rps/cgsb/gainetdinov/ig/lai/genomes/dsim_v3/Drosophila_simulans_v3 $i.collapsed.fa | awk '{split(\$1,a,\"-\");print a[1]\"\\t\"a[2]\"\\t0\"}' > $i.untailedNtailed.index; awk '(FNR%2==1){split(substr(\$1,2),a,\"-\"); print \">\"substr(a[1],1,length(a[1])-1)\"-\"a[2]; print substr(a[1],1,length(a[1])-1)}' $i.un > $i.minus1; bowtie -f -k 1 --un $i.un -v 0 /projects/rps/cgsb/gainetdinov/ig/lai/genomes/dsim_v3/Drosophila_simulans_v3 $i.minus1 | awk '{split(\$1,a,\"-\");print a[1]\"\\t\"a[2]\"\\t1\"}' >> $i.untailedNtailed.index; awk '(FNR%2==1){split(substr(\$1,2),a,\"-\"); print \">\"substr(a[1],1,length(a[1])-1)\"-\"a[2]; print substr(a[1],1,length(a[1])-1)}' $i.un > $i.minus2; bowtie -f -k 1 --un $i.un -v 0 /projects/rps/cgsb/gainetdinov/ig/lai/genomes/dsim_v3/Drosophila_simulans_v3 $i.minus2 | awk '{split(\$1,a,\"-\");print a[1]\"\\t\"a[2]\"\\t2\"}' >> $i.untailedNtailed.index; awk '(FNR%2==1){split(substr(\$1,2),a,\"-\"); print \">\"substr(a[1],1,length(a[1])-1)\"-\"a[2]; print substr(a[1],1,length(a[1])-1)}' $i.un > $i.minus3; bowtie -f -k 1 --un $i.un -v 0 /projects/rps/cgsb/gainetdinov/ig/lai/genomes/dsim_v3/Drosophila_simulans_v3 $i.minus3 | awk '{split(\$1,a,\"-\");print a[1]\"\\t\"a[2]\"\\t3\"}' >> $i.untailedNtailed.index"; done

#convert untailedNtailed.index files into rpm files. Output columns mean the following:
#1-coordinates, for multimappers: just one of many
#2-strand
#3-templated sequence
#4-total rpm
#5-rpm with nontemplated nucleotides
for i in $(ls *.untailedNtailed.index); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk 'BEGIN{FS=OFS=\"\\t\"}(\$3==0){nontailed[\$1]+=\$2; all[\$1]=1; alluniq+=\$2}(\$3>0){tailed[\$1]+=\$2;all[\$1]=1; alluniq+=\$2}END{for (r in all){print \"na\\tna\\t\"r\"\\t\"(tailed[r]+nontailed[r])*1000000/alluniq\"\\t\"tailed[r]*1000000/alluniq}}' $i | sort -k4gr > $i.rpm"; done

#align on dm6.46.59 with 18nt+ filter
module load bowtie/1.3.1
for i in $(find . -maxdepth 1 -name "*.rpm"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk 'BEGIN{FS=OFS=\"\\t\"}(length(\$3)>=18){print \">\"\$3\"-\"\$4; print \$3}' $i > $i.18plus.fa; bowtie -f -v 0 -a /scratch/ig2486/lai/genomes/dsim_v3/Drosophila_simulans_v3 $i.18plus.fa | awk '{print \$3\"\\t\"\$4\"\\t\"(\$4+length(\$5))\"\\t\"\$1\"\\t\"\$7+1\"\\t\"\$2}' > $i.18plus.bowtie; awk 'BEGIN{FS=OFS=\"\\t\"}(FNR==NR){places[\$4]++}(FNR<NR){\$5=places[\$4];split(\$4,fields,\"-\");\$4=fields[2];\$7=fields[1];print}' $i.18plus.bowtie $i.18plus.bowtie > $i.18plus.realbed2; rm $i.18plus.fa $i.18plus.bowtie "; done
#keep only 20-24nt reads
for i in $(find . -maxdepth 1 -name "*.20plus.realbed2"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "awk 'BEGIN{FS=OFS=\"\\t\"}(length(\$7)>=20)&&(length(\$7)<=24)' $i > ${i/.20plus.realbed2/.2024.realbed2} "; done

#make bedgraph for all 5'ends apportioned
module load bedtools/2.26.0
for i in $(find . -maxdepth 1 -name "*.realbed2"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "awk '(\$6==\"+\"){aplus[\$1,\$2]+=\$4/\$5}(\$6==\"-\"){aminus[\$1,\$3]+=\$4/\$5}END{for (ij in aplus) {split(ij,indices,SUBSEP); i=indices[1]; j=indices[2]; print i\"\\t\"j\"\\t\"j+1\"\\t\"aplus[ij] };for (ij in aminus) {split(ij,indices,SUBSEP); i=indices[1]; j=indices[2]; print i\"\\t\"j-1\"\\t\"j\"\\t-\"aminus[ij]}}' $i > $i.read_app.bedgraph"; done

#convert bedgraphs to bigWig
for i in $(find . -maxdepth 1 -name "*.bedgraph"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "sort -k1,1 -k2,2n $i > $i.srt; awk '(\$4>0)' $i.srt > $i.plus; awk '(\$4<0)' $i.srt > $i.minus; /projects/rps/cgsb/gainetdinov/pipelines/piPipes/bin/bedGraphToBigWig $i.plus /projects/rps/cgsb/gainetdinov/ig/lai/genomes/dsim_v3/Drosophila_simulans_v3.genome $i.plus.bigWig; /projects/rps/cgsb/gainetdinov/pipelines/piPipes/bin/bedGraphToBigWig $i.minus /projects/rps/cgsb/gainetdinov/ig/lai/genomes/dsim_v3/Drosophila_simulans_v3.genome $i.minus.bigWig; rm $i.plus $i.minus; rm $i.srt"; done

#normalization coefficient with miRNAs
module load bowtie/1.3.1
for i in $(ls *.rpm); do  /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '{print \">\"\$4; print \$3}' $i > $i.fa; bowtie -f --norc -k 1 -v 0 dsim.hairpin_dec2023.T $i.fa  | awk '(length(\$5)>17){print \$3\"\\t\"\$4\"\\t\"(\$4+length(\$5))\"\\t\"\$1\"\\t\"\$7+1\"\\t\"\$2\"\\t\"\$5}' | sort -k1,1 > $i.hairpin.bed2; rm $i.fa"; done
for i in $(ls *.hairpin.bed2); do echo $i;  awk 'BEGIN{FS=OFS="\t"}($6=="+"){total+=$4}END{print FILENAME"\t"total}' $i >> all.hairpin.derived.ppm.xls; done

ago2_sRNA_rep1	131848
ago2_sRNA_rep2	153778

dcr2_sRNA_rep1	252384
dcr2_sRNA_rep2	222069

wXD1_sRNA_rep1	292183
wXD1_sRNA_rep2	269665

