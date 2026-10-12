#unzip
for i in $(find . -name "*_R1.fastq.gz"); do mv $i .; done

for i in $(ls *gz); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "gzip -d  $i"; done

#trim the adapter
module load cutadapt/4.9
for i in $(ls *.fastq); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "cutadapt -a TGGAATTCTCGGGTGCCAAGG  -m 31 --overlap 15 --discard-untrimmed -o ${i/.fastq/.trimmed} $i  1> $i.txt"; done

#check lengths
for i in $(find . -maxdepth 1 -name "*.trimmed"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(NR%4==1){name=\$1}(NR%4==2){total++;if((substr(\$1,length(\$1)-11,3)==\"GTC\")&&(substr(\$1,length(\$1)-5,3)==\"TAG\")&&(((substr(\$1,4,3)==\"CGA\")&&(substr(\$1,10,3)==\"TAC\"))||((substr(\$1,4,3)==\"ATC\")&&(substr(\$1,10,3)==\"AGT\")))){umis++;if(a[\$1]!=1){nondup++;a[\$1]=1;longer18++; print name; print substr (\$1,16,length (\$1)-30);getline; print; getline; print substr (\$1,16,length (\$1)-30)}}}' $i > $i.deUMI.dedupall" ; done 
for i in $(ls *.dedupall); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(NR%4==2){a[length (\$1)]++}END{printf(FILENAME);for (i=1;i<=79;i++){printf(\"\\t\");if(a[i]!=\"\"){printf(a[i])}else{printf(\"0\")}};printf(\"\\n\")}' $i > $i.lendist"; done
cat *.lendist > lendist_after_dedup.txt

#UMI:remove duplicates and anything <18nt
for i in $(find . -maxdepth 1 -name "*.trimmed"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(NR%4==1){name=\$1}(NR%4==2){total++;if((substr(\$1,length(\$1)-11,3)==\"GTC\")&&(substr(\$1,length(\$1)-5,3)==\"TAG\")&&(((substr(\$1,4,3)==\"CGA\")&&(substr(\$1,10,3)==\"TAC\"))||((substr(\$1,4,3)==\"ATC\")&&(substr(\$1,10,3)==\"AGT\")))){umis++;if(a[\$1]!=1){nondup++;a[\$1]=1;if(length(\$1)>47){longer18++; print name; print substr (\$1,16,length (\$1)-30);getline; print; getline; print substr (\$1,16,length (\$1)-30)}}}}END{print FILENAME\"\\t\"total\"\\t\"umis\"\\t\"nondup\"\\t\"longer18 > FILENAME\".dup\"}' $i > $i.deUMI.dedup" ; done 
cat *.dup > dedup.txt

#remove rRNA from dmel
module load bowtie/1.3.1
for i in $(ls *.deUMI.dedup); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "bowtie --un $i.x_filter_1mm -k 1 -v 1 /projects/rps/cgsb/gainetdinov/pipelines/dm6/dm6_rRNA $i > /dev/null" ; done 

for i in $(ls *.x_filter_1mm); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(NR%4==2){a[length (\$1)]++}END{printf(FILENAME);for (i=1;i<=79;i++){printf(\"\\t\");if(a[i]!=\"\"){printf(a[i])}else{printf(\"0\")}};printf(\"\\n\")}' $i > $i.lendist"; done
cat *.lendist > lendist_xRNA.txt




#extract spikein counts
module load bioinformatics/20251223
for i in $(find . -maxdepth 1 -name "*.x_filter_1mm"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "bowtie --norc --un $i.x_spikein -v 0 -x /projects/rps/cgsb/gainetdinov/pipelines/9oligo.set $i > $i.tmp; awk 'BEGIN{FS=OFS=\"\\t\"}(substr(\$3,index(\$3,\"-\")+1)==length(\$5)){spike[\$3]++}END{for (i in spike){print i\"\\t\"spike[i]}}' $i.tmp > $i.spikein"; done
#merge spikein count data
gawk '{a[$1][FILENAME]=$2}END{printf "name";for (file in a["114-26"]){printf "\t"file};printf("\n");for (spikein in a){printf spikein; for (file in a["114-26"]){if (a[spikein][file]==""){printf "\t0"}else{printf "\t"a[spikein][file]}};printf ("\n")}}' *.spikein > SRS_spikein.xls

#Collapse x_spikein and get lendist for mappable and unmappable (with 1 mismatch allowed) to use with "dirty" spike-in quantification (i.e., before Tailor, but with just -v 1)
module load bioinformatics/20251223
for i in $(ls *.x_spikein *x_filter_1mm.fq); do  /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(FNR%4==2){a[toupper(\$1)]++}END{for (i in a){print \">\"a[i];print i}}' $i > $i.collapsed.fa;  bowtie -f --al $i.mapped.fa --un $i.unmapped.fa -v 1 -x /projects/rps/cgsb/gainetdinov/pipelines/dm6/dm6.46.59 $i.collapsed.fa > $i.temp; rm $i.temp; awk '(NR%2==1){num=substr(\$1,2); getline; a[length (\$1)]+=num}END{printf(FILENAME);for (i=1;i<=55;i++){printf(\"\\t\");if(a[i]!=\"\"){printf(a[i])}else{printf(\"0\")}};printf(\"\\n\")}' $i.mapped.fa > $i.v1; awk '(NR%2==1){num=substr(\$1,2); getline; a[length (\$1)]+=num}END{printf(FILENAME);for (i=1;i<=55;i++){printf(\"\\t\");if(a[i]!=\"\"){printf(a[i])}else{printf(\"0\")}};printf(\"\\n\")}' $i.unmapped.fa >> $i.v1"; done
cat *.v1 > dm6v1.xls

gawk 'BEGIN{FS=OFS="\t"}(FNR%2==1){num=substr($1,2);getline;if((length($1)==21)&&(num>10)){name=FILENAME; a[$1][name]=num; a["reference"][name]=10}}END{printf "name";for (i in a["reference"]){printf "\t"i};printf("\n");for (r in a){printf r; for (f in a["reference"]){if ((a[r][f]=="0")||(a[r][f]=="")){printf "\t0"}else{printf "\t"a[r][f]}};printf ("\n")}}' SRS_Dcr2_*mapped.fa  | awk '($1!="reference")' > dmel_m_um.xls


#get top unmapped 21-nt reads
for i in $(ls *.unmapped.fa); do echo $i; awk '(FNR%2==1){num=substr($1,2);getline;if(length($1)==21){print num"\t"$1}}' $i | sort -k1,1nr > $i.unmpd; done

#align with up to 3 tailed nts. Output columns mean the following:
#1-templated smallRNA seq
#2-read count
#3-number of non-templated nucleotides
module load bowtie/1.3.1
for i in $(ls *.x_spikein); do  /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(FNR%4==2){a[toupper(\$1)]++}END{for (i in a){print \">\"i\"-\"a[i];print i}}' $i > $i.collapsed.fa; bowtie -f -k 1 --un $i.un -v 0 /projects/rps/cgsb/gainetdinov/pipelines/dm6/dm6.46.59 $i.collapsed.fa | awk '{split(\$1,a,\"-\");print a[1]\"\\t\"a[2]\"\\t0\"}' > $i.untailedNtailed.index; awk '(FNR%2==1){split(substr(\$1,2),a,\"-\"); print \">\"substr(a[1],1,length(a[1])-1)\"-\"a[2]; print substr(a[1],1,length(a[1])-1)}' $i.un > $i.minus1; bowtie -f -k 1 --un $i.un -v 0 /projects/rps/cgsb/gainetdinov/pipelines/dm6/dm6.46.59 $i.minus1 | awk '{split(\$1,a,\"-\");print a[1]\"\\t\"a[2]\"\\t1\"}' >> $i.untailedNtailed.index; awk '(FNR%2==1){split(substr(\$1,2),a,\"-\"); print \">\"substr(a[1],1,length(a[1])-1)\"-\"a[2]; print substr(a[1],1,length(a[1])-1)}' $i.un > $i.minus2; bowtie -f -k 1 --un $i.un -v 0 /projects/rps/cgsb/gainetdinov/pipelines/dm6/dm6.46.59 $i.minus2 | awk '{split(\$1,a,\"-\");print a[1]\"\\t\"a[2]\"\\t2\"}' >> $i.untailedNtailed.index; awk '(FNR%2==1){split(substr(\$1,2),a,\"-\"); print \">\"substr(a[1],1,length(a[1])-1)\"-\"a[2]; print substr(a[1],1,length(a[1])-1)}' $i.un > $i.minus3; bowtie -f -k 1 --un $i.un -v 0 /projects/rps/cgsb/gainetdinov/pipelines/dm6/dm6.46.59 $i.minus3 | awk '{split(\$1,a,\"-\");print a[1]\"\\t\"a[2]\"\\t3\"}' >> $i.untailedNtailed.index"; done


#convert untailedNtailed.index files into rpm files. Output columns mean the following:
#1-coordinates, for multimappers: just one of many
#2-strand
#3-templated sequence
#4-total rpm
#5-rpm with nontemplated nucleotides
for i in $(ls *.untailedNtailed.index); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk 'BEGIN{FS=OFS=\"\\t\"}(\$3==0){nontailed[\$1]+=\$2; all[\$1]=1; alluniq+=\$2}(\$3>0){tailed[\$1]+=\$2;all[\$1]=1; alluniq+=\$2}END{for (r in all){print \"na\\tna\\t\"r\"\\t\"(tailed[r]+nontailed[r])*1000000/alluniq\"\\t\"tailed[r]*1000000/alluniq}}' $i | sort -k4gr > $i.rpm"; done

#get Tailor-aligned length distribution in rpm (length is only for the templated parts)
for i in $(find . -name "*.rpm"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '{untailed[length(\$3)]+=\$4-\$5; tailed[length(\$3)]+=\$5}END{printf(FILENAME);for (i=1;i<=55;i++){printf(\"\\t\");if(untailed[i]!=\"\"){printf(untailed[i])}else{printf(\"0\")}};printf(\"\\n\");printf(FILENAME);printf(\".tailed\");for (i=1;i<=55;i++){printf(\"\\t\");if(tailed[i]!=\"\"){printf(tailed[i])}else{printf(\"0\")}};printf(\"\\n\")}' $i > $i.lendist"; done
cat *.lendist > lendist_tailor.txt

#align on dm6.46.59 with 20nt+ filter
module load bowtie/1.3.1
for i in $(find . -maxdepth 1 -name "*.rpm"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk 'BEGIN{FS=OFS=\"\\t\"}(length(\$3)>=20){print \">\"\$3\"-\"\$4; print \$3}' $i > $i.20plus.fa; bowtie -f -v 0 -a /projects/rps/cgsb/gainetdinov/pipelines/dm6/dm6.46.59 $i.20plus.fa | awk '{print \$3\"\\t\"\$4\"\\t\"(\$4+length(\$5))\"\\t\"\$1\"\\t\"\$7+1\"\\t\"\$2}' > $i.20plus.bowtie; awk 'BEGIN{FS=OFS=\"\\t\"}(FNR==NR){places[\$4]++}(FNR<NR){\$5=places[\$4];split(\$4,fields,\"-\");\$4=fields[2];\$7=fields[1];print}' $i.20plus.bowtie $i.20plus.bowtie > $i.20plus.realbed2; rm $i.20plus.fa $i.20plus.bowtie "; done
#keep only 20-24nt reads
for i in $(find . -maxdepth 1 -name "*.20plus.realbed2"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk 'BEGIN{FS=OFS=\"\\t\"}(length(\$7)<=24)' $i > ${i/.20plus.realbed2/.2024.realbed2} "; done

#align on dm6.46.59 with 18nt+ filter
module load bowtie/1.3.1
for i in $(find . -maxdepth 1 -name "*.rpm"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk 'BEGIN{FS=OFS=\"\\t\"}(length(\$3)>=18){print \">\"\$3\"-\"\$4; print \$3}' $i > $i.18plus.fa; bowtie -f -v 0 -a /projects/rps/cgsb/gainetdinov/pipelines/dm6/dm6.46.59 $i.18plus.fa | awk '{print \$3\"\\t\"\$4\"\\t\"(\$4+length(\$5))\"\\t\"\$1\"\\t\"\$7+1\"\\t\"\$2}' > $i.18plus.bowtie; awk 'BEGIN{FS=OFS=\"\\t\"}(FNR==NR){places[\$4]++}(FNR<NR){\$5=places[\$4];split(\$4,fields,\"-\");\$4=fields[2];\$7=fields[1];print}' $i.18plus.bowtie $i.18plus.bowtie > $i.18plus.realbed2; rm $i.18plus.fa $i.18plus.bowtie "; done


~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#make 5'end bedgraph, bigWig files
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#make bedgraph for all 5'ends apportioned
for i in $(find . -maxdepth 1 -name "*.realbed2"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(\$6==\"+\"){aplus[\$1,\$2]+=\$4/\$5}(\$6==\"-\"){aminus[\$1,\$3]+=\$4/\$5}END{for (ij in aplus) {split(ij,indices,SUBSEP); i=indices[1]; j=indices[2]; print i\"\\t\"j\"\\t\"j+1\"\\t\"aplus[ij] };for (ij in aminus) {split(ij,indices,SUBSEP); i=indices[1]; j=indices[2]; print i\"\\t\"j-1\"\\t\"j\"\\t-\"aminus[ij]}}' $i > $i.read_app.bedgraph"; done
#make bedgraph for all 5'ends unapportioned
for i in $(find . -maxdepth 1 -name "*.realbed2"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(\$6==\"+\"){aplus[\$1,\$2]+=\$4}(\$6==\"-\"){aminus[\$1,\$3]+=\$4}END{for (ij in aplus) {split(ij,indices,SUBSEP); i=indices[1]; j=indices[2]; print i\"\\t\"j\"\\t\"j+1\"\\t\"aplus[ij] };for (ij in aminus) {split(ij,indices,SUBSEP); i=indices[1]; j=indices[2]; print i\"\\t\"j-1\"\\t\"j\"\\t-\"aminus[ij]}}' $i > $i.read_unapp.bedgraph"; done

#convert bedgraphs to bigWig
for i in $(find . -maxdepth 1 -name "*.bedgraph"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "sort -k1,1 -k2,2n $i > $i.srt; awk '(\$4>0)' $i.srt > $i.plus; awk '(\$4<0)' $i.srt > $i.minus; /projects/rps/cgsb/gainetdinov/pipelines/bedGraphToBigWig $i.plus /projects/rps/cgsb/gainetdinov/pipelines/dm6/dm6.46.59.genome $i.plus.bigWig; /projects/rps/cgsb/gainetdinov/pipelines/bedGraphToBigWig $i.minus /projects/rps/cgsb/gainetdinov/pipelines/dm6/dm6.46.59.genome $i.minus.bigWig; rm $i.plus $i.minus; rm $i.srt"; done


#get mirbase for dmel
#num=$(cat hairpin_dec2023.fa | wc -l); awk -v num="$num" '(FNR==1){print}(FNR>1){full=""; while (index($1,">")==0){full=full $1; getline; if (FNR==num){full=full $1; print toupper(full);exit}}; print toupper(full); print}' hairpin_dec2023.fa > hairpin_dec2023.fa.fa
#awk '($0~/Drosophila melanogaster/){print; getline; print}' hairpin_dec2023.fa.fa > dmel.hairpin_dec2023.U.fa
#sed 's/U/T/g' < dmel.hairpin_dec2023.U.fa > dmel.hairpin_dec2023.T.fa
#bowtie-build  dmel.hairpin_dec2023.T.fa  dmel.hairpin_dec2023.T


#miRbase
module load bowtie/1.3.1
for i in $(ls *.rpm); do  /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '{print \">\"\$4; print \$3}' $i > $i.fa; bowtie -f --norc -k 1 -v 0 dmel.hairpin_dec2023.T $i.fa  | awk '(length(\$5)>17){print \$3\"\\t\"\$4\"\\t\"(\$4+length(\$5))\"\\t\"\$1\"\\t\"\$7+1\"\\t\"\$2\"\\t\"\$5}' | sort -k1,1 > $i.hairpin.bed2; rm $i.fa"; done

#count miR derived small RNAs
for i in $(ls *.hairpin.bed2); do echo $i;  awk 'BEGIN{FS=OFS="\t"}($6=="+"){total+=$4}END{print FILENAME"\t"total}' $i >> all.hairpin.derived.ppm.xls; done

SRS_Dcr2_het_rep1_2_R1.trimmed.deUMI.dedup.x_filter_1mm.x_spikein.untailedNtailed.index.rpm.hairpin.bed2	326336
SRS_Dcr2_het_rep2_2_R1.trimmed.deUMI.dedup.x_filter_1mm.x_spikein.untailedNtailed.index.rpm.hairpin.bed2	366682
SRS_Dcr2_het_rep3_2_R1.trimmed.deUMI.dedup.x_filter_1mm.x_spikein.untailedNtailed.index.rpm.hairpin.bed2	449622

SRS_Dcr2_mut_rep1_2_R1.trimmed.deUMI.dedup.x_filter_1mm.x_spikein.untailedNtailed.index.rpm.hairpin.bed2	292196
SRS_Dcr2_mut_rep2_2_R1.trimmed.deUMI.dedup.x_filter_1mm.x_spikein.untailedNtailed.index.rpm.hairpin.bed2	355561
SRS_Dcr2_mut_rep3_2_R1.trimmed.deUMI.dedup.x_filter_1mm.x_spikein.untailedNtailed.index.rpm.hairpin.bed2	379063