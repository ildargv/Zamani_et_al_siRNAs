#unzip
for i in $(ls *.fastq.gz); do echo $i; si=${i/_L001-ds*/}; /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch  "gzip -dk $i"; done

#trim the adapter
module load cutadapt/4.1
for i in $(ls *.fastq); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "cutadapt -a AGATCGGAAGAGCACACGTCT  --discard-untrimmed -m 15 --trimmed-only --overlap 12 -o ${i/.fastq/.trimmed} $i  1> $i.txt"; done
for i in `ls ago2*Dmel*.fastq`; do mv $i ${i/.fastq/.trimmed}; done

#check lengths
for i in $(ls *.trimmed); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(NR%4==2){a[length (\$1)]++}END{printf(FILENAME);for (i=1;i<=79;i++){printf(\"\\t\");if(a[i]!=\"\"){printf(a[i])}else{printf(\"0\")}};printf(\"\\n\")}' $i > $i.lendist"; done
for i in `ls ago2*Dmel*.trimmed`; do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(NR%2==0){a[length (\$1)]++}END{printf(FILENAME);for (i=1;i<=79;i++){printf(\"\\t\");if(a[i]!=\"\"){printf(a[i])}else{printf(\"0\")}};printf(\"\\n\")}' $i > $i.lendist"; done
cat *.lendist > lendist.txt

#remove 4N+4N and anything <15nt
for i in $(find . -maxdepth 1 -name "*.trimmed" | grep -v ago2_Dmel | grep -v ago2_het_Dmel); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "awk '(NR%4==1){name=substr(\$1,2);getline;if(length(\$1)>=23){ print \">\"name; print substr (\$1,5,length (\$1)-8)}}' $i > $i.fa" ; done 
for i in `ls ago2*Dmel*.trimmed`; do mv $i $i.fa; done

#prep of rRNA filter
cat *.fasta > dsim_dmel_rRNA.fa
bowtie-build dsim_dmel_rRNA.fa dsim_dmel_rRNA
#remove rRNA from dmel and dsim
module load bioinformatics/20251223
for i in $(ls *.trimmed.fa); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "bowtie -f --un $i.x_filter_1mm -k 1 -v 1 /projects/rps/cgsb/gainetdinov/ig/lai/genomes/rRNA/dsim_dmel_rRNA $i > /dev/null" ; done 

#make fake fq and filter out <18-nt reads
for i in $(find . -maxdepth 1 -name "*.x_filter_1mm"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(FNR%2==1){if(substr(\$1,2,1)==\"@\"){name=substr(\$1,2)}else{name=\"@\"substr(\$1,2)};getline;l=length(\$1) ;if(l>=18){print name; print; print \"+\";for (i=1;i<=l;i++){printf(\"A\")};printf(\"\n\")}}' $i > $i.fq" ; done 


#Collapse x_spikein and get lendist for mappable and unmappable (with 1 mismatch allowed) to use with "dirty" spike-in quantification (i.e., before Tailor, but with just -v 1)
module load bioinformatics/20251223
for i in $(ls *x_filter_1mm.fq); do  /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(FNR%4==2){a[toupper(\$1)]++}END{for (i in a){print \">\"a[i];print i}}' $i > $i.collapsed.fa;  bowtie -f --al $i.mapped.fa --un $i.unmapped.fa -v 1 -x /projects/rps/cgsb/gainetdinov/ig/lai/genomes/dsim_v3/Drosophila_simulans_v3 $i.collapsed.fa > /dev/null; awk '(NR%2==1){num=substr(\$1,2); getline; a[length (\$1)]+=num}END{printf(FILENAME);for (i=1;i<=55;i++){printf(\"\\t\");if(a[i]!=\"\"){printf(a[i])}else{printf(\"0\")}};printf(\"\\n\")}' $i.mapped.fa > $i.v1; awk '(NR%2==1){num=substr(\$1,2); getline; a[length (\$1)]+=num}END{printf(FILENAME);for (i=1;i<=55;i++){printf(\"\\t\");if(a[i]!=\"\"){printf(a[i])}else{printf(\"0\")}};printf(\"\\n\")}' $i.unmapped.fa >> $i.v1"; done
cat *.v1 > dsim_v3.xls

gawk 'BEGIN{FS=OFS="\t"}(FNR%2==1){num=substr($1,2);getline;if((length($1)==21)&&(num>10)){name=FILENAME; a[$1][name]=num; a["reference"][name]=10}}END{printf "name";for (i in a["reference"]){printf "\t"i};printf("\n");for (r in a){printf r; for (f in a["reference"]){if ((a[r][f]=="0")||(a[r][f]=="")){printf "\t0"}else{printf "\t"a[r][f]}};printf ("\n")}}' *mapped.fa  | awk '($1!="reference")' > dsim_m_um.xls

#get top unmapped 21-nt reads
for i in $(ls *.unmapped.fa); do echo $i; awk '(FNR%2==1){num=substr($1,2);getline;if(length($1)==21){print num"\t"$1}}' $i | sort -k1,1nr > $i.unmpd; done

#make fake fq and filter out <18-nt reads
#for i in $(find . -maxdepth 1 -name "*.x_filter_1mm"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(FNR%2==1){if(substr(\$1,2,1)==\"@\"){name=substr(\$1,2)}else{name=\"@\"substr(\$1,2)};getline;l=length(\$1) ;if(l>=18){print name; print; print \"+\";for (i=1;i<=l;i++){printf(\"A\")};printf(\"\n\")}}' $i > $i.fq" ; done 


#send to Tailor
#for i in `ls *.x_filter_1mm.fq`; do /projects/rps/cgsb/gainetdinov/pipelines/ms_tailor "/projects/rps/cgsb/gainetdinov/pipelines/Tailor/run_tailing_pipeline.sh -i $i -q 20 -T 10 -c 8 -g /projects/rps/cgsb/gainetdinov/pipelines/Tailor/indexes/Drosophila_simulans_v3.fa -o $i.Tailor" ; done


#after Tailor is done, move p20.bed2 files to current directory
for i in $(find . -name "*.p20.bed2"); do mv $i .; done
for i in $(find . -name "*.pdf"); do mv $i .; done

#convert p20.bed2 files into rpm files. Columns mean the following:
#1-coordinates, for multimappers: just on of many
#2-strand
#3-templated sequence
#4-total rpm
#5-rpm with nontemplated nucleotides
for i in $(ls *.p20.bed2); do  /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "awk 'BEGIN{FS=OFS=\"\\t\"}((\$9==0)&&(dealt[\$7]!=1)){nontailed[substr (\$7, 1, length (\$7)-\$9)]+=\$4; all[substr (\$7, 1, length (\$7)-\$9)]=1;coordinates[substr (\$7, 1, length (\$7)-\$9)]=\$1\":\"\$2\"-\"\$3\"\\t\"\$6; alluniq+=\$4; dealt[\$7]=1}((\$9>0)&&(dealt[\$7]!=1)){tailed[substr (\$7, 1, length (\$7)-\$9)]+=\$4;all[substr (\$7, 1, length (\$7)-\$9)]=1 ;coordinates[substr (\$7, 1, length (\$7)-\$9)]=\$1\":\"\$2\"-\"\$3\"\\t\"\$6; alluniq+=\$4; dealt[\$7]=1}END{print \"coordinates\\tstrand\\tsequenceASis\\ttotalRPM\\ttailedRPM\"; for (r in all){print coordinates[r]\"\\t\"r\"\\t\"(tailed[r]+nontailed[r])*1000000/alluniq\"\\t\"tailed[r]*1000000/alluniq}}' $i |sort -k5 -g -r > $i.rpm"; done

#get Tailor-aligned length distribution in rpm (length is only for the templated parts)
for i in $(find . -maxdepth 1 -name "*.p20.bed2.rpm"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '{untailed[length(\$3)]+=\$4-\$5; tailed[length(\$3)]+=\$5}END{printf(FILENAME);for (i=1;i<=55;i++){printf(\"\\t\");if(untailed[i]!=\"\"){printf(untailed[i])}else{printf(\"0\")}};printf(\"\\n\");printf(FILENAME);printf(\".tailed\");for (i=1;i<=55;i++){printf(\"\\t\");if(tailed[i]!=\"\"){printf(tailed[i])}else{printf(\"0\")}};printf(\"\\n\")}' $i > $i.lendist"; done

for i in $(find . -maxdepth 1 -name "*.p20.bed2.rpm.lendist"); do cat $i; done > all_tailor.lendist.txt

#make bowtie index
module load bowtie/1.3.1
/projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "bowtie-build /projects/rps/cgsb/gainetdinov/ig/lai/genomes/dsim_v3/Drosophila_simulans_v3.fa /projects/rps/cgsb/gainetdinov/ig/lai/genomes/dsim_v3/Drosophila_simulans_v3"


#align rpm files onto dm6.pipipes to make realbed2 files with only 24+ nt reads
#1-chr
#2-start
#3-end
#4-rpm (total)
#5-total number of mapping locations in genome
#6-strand
#7-read sequence

module load bowtie/1.3.1
for i in $(find . -maxdepth 1 -name "*.rpm"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "awk 'BEGIN{FS=OFS=\"\\t\"}(length(\$3)>=20){print \">\"\$3\"-\"\$4; print \$3}' $i > $i.20plus.fa; bowtie -f -v 0 -a /projects/rps/cgsb/gainetdinov/ig/lai/genomes/dsim_v3/Drosophila_simulans_v3 $i.20plus.fa | awk '{print \$3\"\\t\"\$4\"\\t\"(\$4+length(\$5))\"\\t\"\$1\"\\t\"\$7+1\"\\t\"\$2}' > $i.20plus.bowtie; awk 'BEGIN{FS=OFS=\"\\t\"}(FNR==NR){places[\$4]++}(FNR<NR){\$5=places[\$4];split(\$4,fields,\"-\");\$4=fields[2];\$7=fields[1];print}' $i.20plus.bowtie $i.20plus.bowtie > $i.20plus.realbed2; rm $i.20plus.fa $i.20plus.bowtie "; done

for i in $(find . -maxdepth 1 -name "*.20plus.realbed2"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "awk 'BEGIN{FS=OFS=\"\\t\"}(length(\$7)<=24)' $i > ${i/.20plus.realbed2/.2024.realbed2} "; done

module load bowtie/1.3.1
for i in $(find . -maxdepth 1 -name "*.rpm"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk 'BEGIN{FS=OFS=\"\\t\"}(length(\$3)>=18){print \">\"\$3\"-\"\$4; print \$3}' $i > $i.18plus.fa; bowtie -f -v 0 -a /scratch/ig2486/lai/genomes/dsim_v3/Drosophila_simulans_v3 $i.18plus.fa | awk '{print \$3\"\\t\"\$4\"\\t\"(\$4+length(\$5))\"\\t\"\$1\"\\t\"\$7+1\"\\t\"\$2}' > $i.18plus.bowtie; awk 'BEGIN{FS=OFS=\"\\t\"}(FNR==NR){places[\$4]++}(FNR<NR){\$5=places[\$4];split(\$4,fields,\"-\");\$4=fields[2];\$7=fields[1];print}' $i.18plus.bowtie $i.18plus.bowtie > $i.18plus.realbed2; rm $i.18plus.fa $i.18plus.bowtie "; done

#get mirbase for dsim
num=$(cat hairpin_dec2023.fa | wc -l); awk -v num="$num" '(FNR==1){print}(FNR>1){full=""; while (index($1,">")==0){full=full $1; getline; if (FNR==num){full=full $1; print toupper(full);exit}}; print toupper(full); print}' hairpin_dec2023.fa > hairpin_dec2023.fa.fa
awk '($0~/Drosophila simulans/){print; getline; print}' hairpin_dec2023.fa.fa > dsim.hairpin_dec2023.U.fa
sed 's/U/T/g' < dsim.hairpin_dec2023.U.fa > dsim.hairpin_dec2023.T.fa
module load bowtie/1.3.1
bowtie-build  dsim.hairpin_dec2023.T.fa  dsim.hairpin_dec2023.T

#count miR derived small RNAs
module load bowtie/1.3.1
for i in $(ls *.rpm); do  /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '{print \">\"\$4; print \$3}' $i > $i.fa; bowtie -f --norc -k 1 -v 0 --al $i.al  dsim.hairpin_dec2023.T $i.fa  > /dev/null"; done
for i in $(ls *.rpm.al); do awk 'BEGIN{FS=OFS="\t"}(FNR%2==1){total+=substr($1,2)}END{print FILENAME"\t"total}' $i ; done > all.hairpin.derived.ppm.xls

ago2_sRNA_rep1.trimmed.fa.x_filter_1mm.p20.bed2.rpm.al	132357
ago2_sRNA_rep2.trimmed.fa.x_filter_1mm.p20.bed2.rpm.al	154464
dcr2_sRNA_rep1.trimmed.fa.x_filter_1mm.p20.bed2.rpm.al	253431
dcr2_sRNA_rep2.trimmed.fa.x_filter_1mm.p20.bed2.rpm.al	223038
wXD1_sRNA_rep1.trimmed.fa.x_filter_1mm.p20.bed2.rpm.al	293301
wXD1_sRNA_rep2.trimmed.fa.x_filter_1mm.p20.bed2.rpm.al	270810



~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#make 5'end bedgraph, bigWig files
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#make bedgraph for all 5'ends apportioned
module load bedtools/2.26.0
for i in $(find . -maxdepth 1 -name "*.realbed2"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "awk '(\$6==\"+\"){aplus[\$1,\$2]+=\$4/\$5}(\$6==\"-\"){aminus[\$1,\$3]+=\$4/\$5}END{for (ij in aplus) {split(ij,indices,SUBSEP); i=indices[1]; j=indices[2]; print i\"\\t\"j\"\\t\"j+1\"\\t\"aplus[ij] };for (ij in aminus) {split(ij,indices,SUBSEP); i=indices[1]; j=indices[2]; print i\"\\t\"j-1\"\\t\"j\"\\t-\"aminus[ij]}}' $i > $i.read_app.bedgraph"; done

#make bedgraph for unique 5'ends
module load bedtools/2.26.0
for i in $(find . -maxdepth 1 -name "*.realbed2"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "awk '(\$6==\"+\")&&(\$5==1){aplus[\$1,\$2]+=\$4}(\$6==\"-\")&&(\$5==1){aminus[\$1,\$3]+=\$4}END{for (ij in aplus) {split(ij,indices,SUBSEP); i=indices[1]; j=indices[2]; print i\"\\t\"j\"\\t\"j+1\"\\t\"aplus[ij]};for (ij in aminus) {split(ij,indices,SUBSEP); i=indices[1]; j=indices[2]; print i\"\\t\"j-1\"\\t\"j\"\\t-\"aminus[ij]}}' $i  > $i.unique.bedgraph"; done

#convert bedgraphs to bigWig
for i in $(find . -maxdepth 1 -name "*.bedgraph"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "sort -k1,1 -k2,2n $i > $i.srt; awk '(\$4>0)' $i.srt > $i.plus; awk '(\$4<0)' $i.srt > $i.minus; /projects/rps/cgsb/gainetdinov/pipelines/piPipes/bin/bedGraphToBigWig $i.plus /projects/rps/cgsb/gainetdinov/ig/lai/genomes/dsim_v3/Drosophila_simulans_v3.genome $i.plus.bigWig; /projects/rps/cgsb/gainetdinov/pipelines/piPipes/bin/bedGraphToBigWig $i.minus /projects/rps/cgsb/gainetdinov/ig/lai/genomes/dsim_v3/Drosophila_simulans_v3.genome $i.minus.bigWig; rm $i.plus $i.minus; rm $i.srt"; done



#get mirbase for dsim
num=$(cat hairpin_dec2023.fa | wc -l); awk -v num="$num" '(FNR==1){print}(FNR>1){full=""; while (index($1,">")==0){full=full $1; getline; if (FNR==num){full=full $1; print toupper(full);exit}}; print toupper(full); print}' hairpin_dec2023.fa > hairpin_dec2023.fa.fa
awk '($0~/Drosophila simulans/){print; getline; print}' hairpin_dec2023.fa.fa > dsim.hairpin_dec2023.U.fa
sed 's/U/T/g' < dsim.hairpin_dec2023.U.fa > dsim.hairpin_dec2023.T.fa
module load bowtie/1.3.1
bowtie-build  dsim.hairpin_dec2023.T.fa  dsim.hairpin_dec2023.T


#miRbase
module load bowtie/1.3.1
for i in $(ls *.rpm); do  /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '{print \">\"\$4; print \$3}' $i > $i.fa; bowtie -f --norc -k 1 -v 0 dsim.hairpin_dec2023.T $i.fa  | awk '(length(\$5)>17){print \$3\"\\t\"\$4\"\\t\"(\$4+length(\$5))\"\\t\"\$1\"\\t\"\$7+1\"\\t\"\$2\"\\t\"\$5}' | sort -k1,1 > $i.hairpin.bed2; rm $i.fa"; done

#count miR derived small RNAs
for i in $(ls *.hairpin.bed2); do echo $i;  awk 'BEGIN{FS=OFS="\t"}($6=="+"){total+=$4}END{print FILENAME"\t"total}' $i >> all.hairpin.derived.ppm.xls; done

ago2_sRNA_rep1.trimmed.fa.x_filter_1mm.p20.bed2.rpm.hairpin.bed2	131848
ago2_sRNA_rep2.trimmed.fa.x_filter_1mm.p20.bed2.rpm.hairpin.bed2	153778
142

dcr2_sRNA_rep1.trimmed.fa.x_filter_1mm.p20.bed2.rpm.hairpin.bed2	252384
dcr2_sRNA_rep2.trimmed.fa.x_filter_1mm.p20.bed2.rpm.hairpin.bed2	222069
237

wXD1_sRNA_rep1.trimmed.fa.x_filter_1mm.p20.bed2.rpm.hairpin.bed2	292183
wXD1_sRNA_rep2.trimmed.fa.x_filter_1mm.p20.bed2.rpm.hairpin.bed2	269665
280
