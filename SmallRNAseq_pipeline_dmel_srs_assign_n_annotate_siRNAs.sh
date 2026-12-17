#find dcr-dependent siRNAs WITHOUT mapping
for i in `ls *.rpm`; do echo $i; awk 'BEGIN{FS=OFS="\t"}((length($3)>=20)&&(length($3)<=24)){print $3"\t"$4}' $i > $i.2024 ; done
#awk '(substr($1,1,20)=="TTGACTCCAACAAGCTCGCT"){print FILENAME"\t"$0}' *2024
gawk 'BEGIN{FS=OFS="\t"}{data[$1][FILENAME]=$2;data["ref"][FILENAME]=0}END{printf "seq";for (i in data["ref"]){printf "\t"i};printf("\n");for (r in data){printf r; for (f in data["ref"]){if (data[r][f]==""){printf "\t0"}else{printf "\t"data[r][f]}};printf ("\n")}}' *.2024 > dmel.2024.seq
column names and total rpm per file:
1 seq
2 SRS_Dcr2_mut_rep2_2_R1.trimmed.deUMI.dedup.x_filter_1mm.x_spikein.untailedNtailed.index.rpm.2024
3 SRS_Dcr2_het_rep2_2_R1.trimmed.deUMI.dedup.x_filter_1mm.x_spikein.untailedNtailed.index.rpm.2024
4 SRS_Dcr2_mut_rep3_2_R1.trimmed.deUMI.dedup.x_filter_1mm.x_spikein.untailedNtailed.index.rpm.2024
5 SRS_Dcr2_mut_rep1_2_R1.trimmed.deUMI.dedup.x_filter_1mm.x_spikein.untailedNtailed.index.rpm.2024
6 SRS_Dcr2_het_rep3_2_R1.trimmed.deUMI.dedup.x_filter_1mm.x_spikein.untailedNtailed.index.rpm.2024
7 SRS_Dcr2_het_rep1_2_R1.trimmed.deUMI.dedup.x_filter_1mm.x_spikein.untailedNtailed.index.rpm.2024

#merge 3 replicates and filter at >1ppm in wt
awk 'BEGIN{FS=OFS="\t"}(FNR==1){print "seq\twt\tdcr2mut"}(($3+$6+$7)>3){print $1"\t"($3+$6+$7)/3"\t"($2+$4+$5)/3}' dmel.2024.seq > dmel.2024.seq_1plus.txt

#merge 20mers then define dcr2-dep and dcr2-indep siRNAs using 10-fold reduction threshold
awk 'BEGIN{FS=OFS="\t"}(FNR>1){wt[substr($1,1,20)]+=$2;dcr2[substr($1,1,20)]+=$3}END{for (i in wt){print i"\t"wt[i]"\t"dcr2[i]}}' dmel.2024.seq_1plus.txt > dmel.2024.seq_1plus.20mers
#dcr2-dep
for fd in 10; do awk -v fd=$fd 'BEGIN{FS=OFS="\t"}($3==0){print}($3!=0){if(($2/$3)>=fd){print}}' dmel.2024.seq_1plus.20mers > dmel.2024.seq_1plus.$fd.dcr2.20mers; done
#dcr2-indep
for fd in 10; do awk -v fd=$fd 'BEGIN{FS=OFS="\t"}($3!=0){if(($2/$3)<fd){print}}' dmel.2024.seq_1plus.20mers > dmel.2024.seq_1plus.$fd.ctrl.dcr2.20mers; done

#add all genome mapping locations
module load bowtie/1.3.1
for i in $(ls *.20mers); do echo $i; awk 'BEGIN{FS=OFS="\t"}{print ">"$1"-"$2"-"$3; print $1}' $i > $i.fa; bowtie -f -v 0 -a /scratch/cgsb/gainetdinov/pipelines/dm6/dm6.46.59 $i.fa | awk '{split($1,a,"-");print $3"\t"$4"\t"($4+length($5))"\t"a[2]"-"a[3]"\t"$7+1"\t"$2"\t"a[1]}' > $i.bowtie; awk 'BEGIN{FS=OFS="\t"}(FNR==NR){places[$7]++}(FNR<NR){$5=places[$7];print}' $i.bowtie $i.bowtie > $i.realbed2; rm $i.fa $i.bowtie; done

#add siRNA annotations using hprnas, cisnats, rmsk, miRNA, gene, rmsk annotations
module load bedtools/intel/2.29.2
for i in $(ls *.20mers.realbed2); do bedtools intersect -wao -a $i -b dmel_final_hprnas_cisnats_mirnas_tes_merged_bookend_genes_new.bed > $i.annot_all_new; done

#collapse annotations
for i in $(ls *.annot_all_new); do echo $i; awk 'BEGIN{FS=OFS="\t"}{a[$7]=a[$7]","$11; b[$7]=b[$7]","$12; c[$7]=$4"-"$5}END{for (i in a){print i"\t"c[i]"\t"a[i]"\t"b[i]}}' $i > $i.col; done

#create yes/no table with dmel_srs_annotations.R
#summarize table
for i in $(ls *.annot_all_new.col.xls); do echo $i; awk 'BEGIN{FS=OFS="\t"}{gsub("\r","",$0);total[$5"\t"$6"\t"$7"\t"$8"\t"$9"\t"$10"\t"$11"\t"$12"\t"$13"\t"$14"\t"$15"\t"$16"\t"$17"\t"$18"\t"$19"\t"$20"\t"$21]++;sum[$5"\t"$6"\t"$7"\t"$8"\t"$9"\t"$10"\t"$11"\t"$12"\t"$13"\t"$14"\t"$15"\t"$16"\t"$17"\t"$18"\t"$19"\t"$20"\t"$21]+=$2}END{for (i in total){print i"\t"sum[i]"\t"total[i]}}' $i > $i.sum.xls; done
#add all genome mapping locations
awk 'BEGIN{FS=OFS="\t"}(FNR==NR){name=""; for (i=5;i<=21;i++){if($i!="."){name=name"_"$i}};annot[$1]=name; more[$1]=$23}(FNR<NR){print $1"\t"$2"\t"$3"\t"$4"_"$5"\t"$7"\t"$6"\t"more[$7] > "new_srs_dmel"annot[$7]".bed"}' dmel.2024.seq_1plus.10.dcr2.20mers.realbed2.annot_all_new.col.xls dmel.2024.seq_1plus.10.dcr2.20mers.realbed2
