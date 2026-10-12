~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#find dcr-dependent siRNAs WITHOUT mapping; in SRS folder
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
for i in `ls wXD*.trimmed.fa.x_filter_1mm.p20.bed2.rpm dcr2*.trimmed.fa.x_filter_1mm.p20.bed2.rpm`; do echo $i; awk 'BEGIN{FS=OFS="\t"}((length($3)>=20)&&(length($3)<=24)){print $3"\t"$4}' $i > $i.2024 ; done
#awk '(substr($1,1,20)=="TTGACTCCAACAAGCTCGCT"){print FILENAME"\t"$0}' *2024
gawk 'BEGIN{FS=OFS="\t"}{data[$1][FILENAME]=$2;data["ref"][FILENAME]=0}END{printf "seq";for (i in data["ref"]){printf "\t"i};printf("\n");for (r in data){printf r; for (f in data["ref"]){if (data[r][f]==""){printf "\t0"}else{printf "\t"data[r][f]}};printf ("\n")}}' dcr2*.2024 wXD*.2024 > all.2024.seq
1-seq
2-dcr2_sRNA_rep1.trimmed.fa.x_filter_1mm.p20.bed2.rpm.2024
3-wXD1_sRNA_rep2.trimmed.fa.x_filter_1mm.p20.bed2.rpm.2024
4-dcr2_sRNA_rep2.trimmed.fa.x_filter_1mm.p20.bed2.rpm.2024
5-wXD1_sRNA_rep1.trimmed.fa.x_filter_1mm.p20.bed2.rpm.2024

#merge replicates
awk 'BEGIN{FS=OFS="\t"}(FNR==1){print "seq\twt\tdcr2mut"}(($3+$5)>2){print $1"\t"($3+$5)/2"\t"($2+$4)/2}' all.2024.seq > all.2024.seq_1plus.txt

#DEPRECATED:choose dcr2 dep siRNAs first then merge 20mers
# for wt in 1 3 5; do for dcr2 in 0.1 0.3 0.5; do awk -v wt=$wt -v dcr2=$dcr2 'BEGIN{FS=OFS="\t"}(FNR==1){print}(FNR>1)&&($2>=wt)&&($3<=dcr2){print}' all.2024.seq_1plus.txt > all.2024.seq_1plus.txt.$wt.$dcr2; done; done
# wc -l *.?.0.?
#   16081 all.2024.seq_1plus.txt.1.0.1
#   17258 all.2024.seq_1plus.txt.1.0.3
#   18020 all.2024.seq_1plus.txt.1.0.5
#    7020 all.2024.seq_1plus.txt.3.0.1
#    7484 all.2024.seq_1plus.txt.3.0.3
#    7639 all.2024.seq_1plus.txt.3.0.5
#    4670 all.2024.seq_1plus.txt.5.0.1
#    5000 all.2024.seq_1plus.txt.5.0.3
#    5096 all.2024.seq_1plus.txt.5.0.5
# for i in `ls all.2024.seq_1plus.txt.?.0.?`; do echo $i; awk 'BEGIN{FS=OFS="\t"}{wt[substr($1,1,20)]+=$2;dcr2[substr($1,1,20)]+=$3}END{n=split(FILENAME,a,".");for (i in wt){if(dcr2[i]<(0.1*a[n])){print i"\t"wt[i]"\t"dcr2[i]}}}' $i > $i.20mers; done

#merge 20mers then define dcr2 dep siRNAs using 10-fold threshold
awk 'BEGIN{FS=OFS="\t"}(FNR>1){wt[substr($1,1,20)]+=$2;dcr2[substr($1,1,20)]+=$3}END{for (i in wt){print i"\t"wt[i]"\t"dcr2[i]}}' all.2024.seq_1plus.txt > all.2024.seq_1plus.20mers
for fd in 10; do awk -v fd=$fd 'BEGIN{FS=OFS="\t"}($3==0){print}($3!=0){if(($2/$3)>=fd){print}}' all.2024.seq_1plus.20mers > all.2024.seq_1plus.$fd.dcr2.20mers; done
for fd in 10; do awk -v fd=$fd 'BEGIN{FS=OFS="\t"}($3!=0){if(($2/$3)<fd){print}}' all.2024.seq_1plus.20mers > all.2024.seq_1plus.$fd.ctrl.dcr2.20mers; done


#check siRNA abundance in Ago2 mutants
for i in `ls ago2*.trimmed.fa.x_filter_1mm.p20.bed2.rpm`; do echo $i; awk 'BEGIN{FS=OFS="\t"}((length($3)>=20)&&(length($3)<=24)){print $3"\t"$4}' $i > $i.2024 ; done
gawk 'BEGIN{FS=OFS="\t"}{data[$1][FILENAME]=$2;data["ref"][FILENAME]=0}END{printf "seq";for (i in data["ref"]){printf "\t"i};printf("\n");for (r in data){printf r; for (f in data["ref"]){if (data[r][f]==""){printf "\t0"}else{printf "\t"data[r][f]}};printf ("\n")}}' ago2*.2024 | awk '($1!="ref")'> ago2.2024.seq
awk 'BEGIN{FS=OFS="\t"}(FNR>1){ago2[substr($1,1,20)]+=($2+$3)/2}END{for (i in ago2){print i"\t"ago2[i]}}' ago2.2024.seq > ago2.2024.seq.20mers

awk 'BEGIN{FS=OFS="\t"}(FNR==NR){wt[$1]=$2;dcr2[$1]=$3}(FNR<NR){if(wt[$1]!=""){print $1"\t"wt[$1]"\t"dcr2[$1]"\t"$2}}' all.2024.seq_1plus.10.dcr2.20mers ago2.2024.seq.20mers | sort -k4,4nr > all.2024.seq_1plus.10.dcr2.all_in_ago2.20mers
awk 'BEGIN{FS=OFS="\t"}(FNR==NR){wt[$1]=$2;dcr2[$1]=$3}(FNR<NR){if(wt[$1]!=""){print $1"\t"wt[$1]"\t"dcr2[$1]"\t"$2}}' all.2024.seq_1plus.10.ctrl.dcr2.20mers ago2.2024.seq.20mers | sort -k4,4nr > all.2024.seq_1plus.10.ctrl.dcr2.all_in_ago2.20mers

#all, non-dcr2-dep, dcr2-dep, ago2-up: all mappers in bed
module load bowtie/1.3.1
for i in $(ls all.2024.seq_1plus.10.ctrl.dcr2.all_in_ago2.20mers); do echo $i; awk 'BEGIN{FS=OFS="\t"}{print ">"$1"-"$2"-"$3"-"$4; print $1}' $i > $i.fa; bowtie -f -v 0 -a /scratch/ig2486/lai/genomes/dsim_v3/Drosophila_simulans_v3 $i.fa | awk '{split($1,a,"-");print $3"\t"$4"\t"($4+length($5))"\t"a[2]"-"a[3]"-"a[4]"\t"$7+1"\t"$2"\t"a[1]}' > $i.bowtie; awk 'BEGIN{FS=OFS="\t"}(FNR==NR){places[$7]++}(FNR<NR){$5=places[$7];print}' $i.bowtie $i.bowtie > $i.realbed2; rm $i.fa $i.bowtie; done



#map siRNAs using hprnas, cisnats, rmsk, miRNA annotations
# for i in $(ls all.2024.seq_1plus.20mers.10.fd.realbed2 all.2024.seq_1plus.20mers.10.fd.ago2.realbed2); do bedtools intersect -wao -a $i -b dsim_final_hprnas_cisnats_mirnas_tes_merged.bed > $i.annot; done
module load bedtools/intel/2.29.2
for i in $(ls all.2024.seq_1plus.10.ctrl.dcr2.all_in_ago2.20mers.realbed2); do bedtools intersect -wao -a $i -b dsim_final_hprnas_cisnats_mirnas_tes_merged_bookend_lncRNAs_genes.bed > $i.annot_all; done

#collapse annot
for i in $(ls all.2024.seq_1plus.10.ctrl.dcr2.all_in_ago2.20mers.realbed2.annot_all); do echo $i; awk 'BEGIN{FS=OFS="\t"}{a[$7]=a[$7]","$11; b[$7]=b[$7]","$12; c[$7]=$4"-"$5}END{for (i in a){print i"\t"c[i]"\t"a[i]"\t"b[i]}}' $i > $i.col; done

#create yes/no table in R
for i in $(ls *.annot_all.col.xls); do echo $i; awk 'BEGIN{FS=OFS="\t"}{total[$5"\t"$6"\t"$7"\t"$8"\t"$9"\t"$10"\t"$11"\t"$12"\t"$13"\t"$14"\t"$15"\t"$16"\t"$17]++;sum[$5"\t"$6"\t"$7"\t"$8"\t"$9"\t"$10"\t"$11"\t"$12"\t"$13"\t"$14"\t"$15"\t"$16"\t"$17]+=$2}END{for (i in total){print i"\t"sum[i]"\t"total[i]}}' $i > $i.sum.xls; done


awk 'BEGIN{FS=OFS="\t"}(FNR==NR){name=""; for (i=5;i<=17;i++){if($i!="."){name=name"_"$i}};annot[$1]=name; more[$1]=$19}(FNR<NR){print $1"\t"$2"\t"$3"\t"$4"_"$5"\t"$7"\t"$6"\t"more[$7] > "srs_dsim"annot[$7]".bed"}' all.2024.seq_1plus.10.dcr2.20mers.realbed2.annot_all.col.xls all.2024.seq_1plus.10.dcr2.20mers.realbed2

#NEW:map siRNAs using hprnas, cisnats, rmsk, miRNA annotations
# for i in $(ls all.2024.seq_1plus.20mers.10.fd.realbed2 all.2024.seq_1plus.20mers.10.fd.ago2.realbed2); do bedtools intersect -wao -a $i -b dsim_final_hprnas_cisnats_mirnas_tes_merged.bed > $i.annot; done
module load bedtools/intel/2.29.2
for i in $(ls all.2024.seq_1plus.10*.dcr2.20mers.realbed2); do bedtools intersect -wao -a $i -b dsim_final_hprnas_cisnats_mirnas_tes_merged_bookend_lncRNAs_genes_new.bed > $i.annot_all_new; done

#collapse annot
for i in $(ls all.2024.seq_1plus.10*.dcr2.20mers.realbed2.annot_all_new); do echo $i; awk 'BEGIN{FS=OFS="\t"}{a[$7]=a[$7]","$11; b[$7]=b[$7]","$12; c[$7]=$4"-"$5}END{for (i in a){print i"\t"c[i]"\t"a[i]"\t"b[i]}}' $i > $i.col; done

#create yes/no table in R
for i in $(ls *.annot_all_new.col.xls); do echo $i; awk 'BEGIN{FS=OFS="\t"}{total[$5"\t"$6"\t"$7"\t"$8"\t"$9"\t"$10"\t"$11"\t"$12"\t"$13"\t"$14"\t"$15"\t"$16"\t"$17"\t"$18"\t"$19"\t"$20]++;sum[$5"\t"$6"\t"$7"\t"$8"\t"$9"\t"$10"\t"$11"\t"$12"\t"$13"\t"$14"\t"$15"\t"$16"\t"$17"\t"$18"\t"$19"\t"$20]+=$2}END{for (i in total){print i"\t"sum[i]"\t"total[i]}}' $i > $i.sum.xls; done


awk 'BEGIN{FS=OFS="\t"}(FNR==NR){name=""; for (i=5;i<=20;i++){if($i!="."){name=name"_"$i}};annot[$1]=name; more[$1]=$22}(FNR<NR)&&($5==1)&&(annot[$7]!~/cisnat/)&&(annot[$7]!~/hprna/)&&(annot[$7]!~/rmsk/)&&(annot[$7]!~/simple_low/)&&(annot[$7]!~/target_gene/)&&(annot[$7]!~/miRNA/)&&(annot[$7]!~/ncrna/){print $1"\t"$2"\t"$3"\t"$4"_"$5"\t"$7"\t"$6"\t"more[$7] > "srs_dsim"annot[$7]"_1.bed"}' all.2024.seq_1plus.10.dcr2.20mers.realbed2.annot_all_new.col.xls all.2024.seq_1plus.10.dcr2.20mers.realbed2


awk 'BEGIN{FS=OFS="\t"}(FNR==NR){name=""; for (i=5;i<=20;i++){if($i!="."){name=name"_"$i}};annot[$1]=name; more[$1]=$22}(FNR<NR)&&(annot[$7]~/miRNA/){print $1"\t"$2"\t"$3"\t"$4"_"$5"\t"$7"\t"$6"\t"more[$7] }' all.2024.seq_1plus.10.dcr2.20mers.realbed2.annot_all_new.col.xls all.2024.seq_1plus.10.dcr2.20mers.realbed2 > srs_dsim_mirnas.bed
