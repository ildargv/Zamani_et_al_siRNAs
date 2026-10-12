awk 'BEGIN{FS=OFS="\t"}(FILENAME=="all.setup.dm_dcr2_be.deseq2")&&($NF!="NA\r"){gsub("\r","",$0);change[$1]=$3"\t"$NF}(FILENAME~/dm6.46.59_n_bookend.gtf.gtn/)&&(change[$1"_"$2]!=""){gene[$3]=$1"_"$2}(FILENAME~/dm6.46.59_n_bookend.gtf.fasta.fa.as/)&&(FNR%2==1){split(substr($1,2),a," "); transcript=a[1]; if(gene[transcript]!=""){gsub(" ",";",$0);print transcript"\t"gene[transcript]"\t"change[gene[transcript]]"\t"substr($1,2); getline;print}}' all.setup.dm_dcr2_be.deseq2 /scratch/ig2486/lai/genomes/dmel/dm6.46.59_n_bookend.gtf.gtn /scratch/ig2486/lai/genomes/dmel/dm6.46.59_n_bookend.gtf.fasta.fa.as > dmel_dcr2_be_all_FClog2.txt

for x in 7; do for y in {14..19}; do if [ $(($x + $y)) -lt 22 ]; then for sirna in $(ls dmel.2024.seq_1plus.10.dcr2.20mers.realbed2.annot_all.col.xls); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_120h.sbatch "awk -v x=$x -v y=$y 'BEGIN{FS=OFS=\"\\t\"}(FNR==NR){f=FILENAME;sirna_n++;siRNA_abund[sirna_n]=\$2;sirna[sirna_n]=substr(\$1,x,y);sirna_full[sirna_n]=\$1;as=\"\";for (j=length(\$1);j>=1;j--){if(substr(\$1,j,1)==\"A\"){as=as\"T\"};if(substr(\$1,j,1)==\"T\"){as=as\"A\"};if(substr(\$1,j,1)==\"G\"){as=as\"C\"};if(substr(\$1,j,1)==\"C\"){as=as\"G\"}};sirna_full_as[sirna_n]=as;sirna_info[sirna_n]=\$2\"\\t\"\$3\"\\t\"\$4\"\\t\"\$5\"\\t\"\$6\"\\t\"\$7\"\\t\"\$8\"\\t\"\$9\"\\t\"\$10\"\\t\"\$11\"\\t\"\$12\"\\t\"\$13\"\\t\"\$14\"\\t\"\$15\"\\t\"\$16\"\\t\"\$17\"\\t\"\$18\"\\t\"\$19\"\\t\"\$20\"\\t\"\$21}(FNR<NR)&&(FNR%2==1){transcript_name=\$1\"\\t\"\$2\"\\t\"\$3\"\\t\"\$4; info=\$5; getline; for (i=1;i<=sirna_n;i++){n=split(\$1,a,sirna[i]);if(n>1){pos=0;for(k=1;k<n;k++){if(k==1){pos=(length(a[k]))}else{pos+=(y+length(a[k]))};if(substr(sirna_full[i],x+y,1)!=substr(a[k+1],1,1)){if((x==2)||((x==3)&&(substr(sirna_full[i],x-1,1)!=substr(a[k],length(a[k]),1)))||((x>3)&&(substr(sirna_full[i],x-1,1)!=substr(a[k],length(a[k]),1))&&(substr(sirna_full[i],x-2,1)!=substr(a[k],length(a[k])-1,1)))){type=\"na\";pos+=(10-x+1);pos=length(\$1)-pos;
o=split(info,dat,\";\");
for (j=1;j<=o;j++){
if(substr(dat[j],1,4)==\"loc:\"){split(substr(dat[j],5),chrstr,\"|\")};
if(substr(dat[j],1,5)==\"segs:\"){split(substr(dat[j],6),segs,\",\")};
if(substr(dat[j],1,6)==\"exons:\"){m=split(substr(dat[j],7),exons,\",\")}};
for (j=1;j<=m;j++){split(segs[j],b,\"-\");if (pos<b[2]){exon=j;shift=pos-(b[1]-1);break}};
if(chrstr[3]==\"+\"){split(exons[exon],b,\"-\");coord=chrstr[1]\":\"(b[1]-1+shift)\"-\"(b[1]+shift)\"\\t+\"};
if(chrstr[3]==\"-\"){split(exons[m-exon+1],b,\"-\");coord=chrstr[1]\":\"(b[2]-shift-1)\"-\"(b[2]-shift)\"\\t-\"};
if(index(\$1,sirna_full[i])>0){type=\"self_as\"};
if(index(\$1,sirna_full_as[i])>0){type=\"self\"};
print transcript_name\"\\t\"sirna_full[i]\"\\t\"type\"\\t\"sirna_info[i]\"\\t\"coord}}}}}}' $sirna dmel_dcr2_be_all_FClog2.txt > $sirna.$x.$y.all.txt"; done; fi; done; done

#for x in 2; do for y in {15..19}; do for j in {2..19}; do if [ $j -le $y ]; then for sirna in $(ls dmel.2024.seq_1plus.10.*dcr2.20mers.realbed2.annot_all.col.xls); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_24h.sbatch "awk -v x=$x -v y=$y -v j=$j 'BEGIN{FS=OFS=\"\\t\"}(FNR==NR){f=FILENAME;sirna_n++;siRNA_abund[sirna_n]=\$2;sirna_full[sirna_n]=\$1;as=\"\";for (k=length(\$1);k>=1;k--){if(substr(\$1,k,1)==\"A\"){as=as\"T\"};if(substr(\$1,k,1)==\"T\"){as=as\"A\"};if(substr(\$1,k,1)==\"G\"){as=as\"C\"};if(substr(\$1,k,1)==\"C\"){as=as\"G\"}};sirna_full_as[sirna_n]=as;sirna_info[sirna_n]=\$2\"\\t\"\$3\"\\t\"\$4\"\\t\"\$5\"\\t\"\$6\"\\t\"\$7\"\\t\"\$8\"\\t\"\$9\"\\t\"\$10\"\\t\"\$11\"\\t\"\$12\"\\t\"\$13\"\\t\"\$14\"\\t\"\$15\"\\t\"\$16\"\\t\"\$17\"\\t\"\$18\"\\t\"\$19\"\\t\"\$20\"\\t\"\$21}(FNR<NR)&&(FNR%2==1){transcript_name=\$1\"\\t\"\$2\"\\t\"\$3\"\\t\"\$4; getline; for (i=1;i<=sirna_n;i++){{if (j<=int(y/2)){n=split(\$1,a,substr(sirna_full[i],j+1,x+y-j-1));if(n>1){for (k=1;k<n;k++){if((substr(sirna_full[i],x+y,1)!=substr(a[k+1],1,1))&&(substr(sirna_full[i],j,1)!=substr(a[k],length(a[k]),1))&&(substr(sirna_full[i],x,j-x)==substr(a[k],length(a[k])-j+x,j-x))){type=\"na\";if(index(\$1,sirna_full[i])>0){type=\"self_as\"};if(index(\$1,sirna_full_as[i])>0){type=\"self\"}; print transcript_name\"\\t\"sirna_full[i]\"\\t\"type\"\\t\"sirna_info[i]}}}};if (j>int(y/2)){n=split(\$1,a,substr(sirna_full[i],x,j-x));if(n>1){for(k=1;k<n;k++){if((substr(sirna_full[i],x+y,1)!=substr(a[k+1],x+y-j+1,1))&&(substr(sirna_full[i],j,1)!=substr(a[k+1],1,1))&&(substr(sirna_full[i],j+1,x+y-j-1)==substr(a[k+1],2,x+y-j-1))){type=\"na\";if(index(\$1,sirna_full[i])>0){type=\"self_as\"};if(index(\$1,sirna_full_as[i])>0){type=\"self\"}; print transcript_name\"\\t\"sirna_full[i]\"\\t\"type\"\\t\"sirna_info[i]}}}}}}}' $sirna dmel_dcr2_be_all_FClog2.txt > $sirna.$x.$y.$j.mm.txt"; done; fi;done; done;  done

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#create a list of cis-nats and hpRNAsm to exclude from merged target analyses in /scratch/ig2486/lai/matches/dmel
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#make bedgraph for all 5'ends apportioned
#awk 'BEGIN{FS=OFS="\t"}($3=="gene"){split($9,a,"\"");print $1"\t"$4-1"\t"$5"\t"a[2]"\tna\t"$7}' dsim_v3_genes_n_all_bookend.gtf > dsim_v3_genes_n_all_bookend_genes.bed
#cat <(cut -f1-4 dmel_final_testis_cisnats.bed) Dmel_known_hairpins.bed > dmel_final_testis_cisnats_n_hprnas.bed 

#awk 'BEGIN{FS=OFS="\t"}($3=="gene"){split($9,a,"\"");print $1"\t"$4-1"\t"$5"\t"a[2]"\tna\t"$7}' ../../genomes/dmel/dm6.46.59_n_bookend.gtf > dm6.46.59_n_bookend_genes.bed

#module load bedtools/intel/2.29.2
#bedtools intersect -wo -a dmel_final_testis_cisnats_n_hprnas.bed -b dm6.46.59_n_bookend_genes.bed > dmel_final_testis_cisnats_n_hprnas.genes

#awk 'BEGIN{FS=OFS="\t"}(FNR==NR){gsub ("\r","",$0); deseq[$1]=$0}(FNR<NR){for (g in deseq){if(index(g,$8"_")==1){print $0"\t"deseq[g]}}}' all.setup.dm_dcr2_be.deseq2 dmel_final_testis_cisnats_n_hprnas.genes > dmel_final_testis_cisnats_n_hprnas.genes.txt

#cp ../../srs/dmel/dmel.2024.seq_1plus.10.dcr2.20mers.realbed2 .
#awk 'BEGIN{FS=OFS="\t"}($6=="+")&&(FNR==NR){split($4,a,"-");aplus[$1,$2]+=a[1]}($6=="-")&&(FNR==NR){split($4,a,"-");aminus[$1,$3-1]+=a[1]}(FNR<NR){p=0;m=0;for (i=$2;i<=$3;i++){p+=aplus[$1,i];m+=aminus[$1,i]};print $0"\t"p"\t"m}' dmel.2024.seq_1plus.10.dcr2.20mers.realbed2 dmel_final_testis_cisnats_n_hprnas.genes.txt > dmel_final_testis_cisnats_n_hprnas.genes.siRNAs.txt

#awk 'BEGIN{FS=OFS="\t"}($6=="+")&&(FNR==NR){split($4,a,"-");aplus[$1,$2]+=a[1]}($6=="-")&&(FNR==NR){split($4,a,"-");aminus[$1,$3-1]+=a[1]}(FNR<NR){p=0;m=0;for (i=$2;i<=$3;i++){p+=aplus[$1,i];m+=aminus[$1,i]};print $0"\t"p"\t"m}'  dmel_final_testis_cisnats_n_hprnas.genes.siRNAs.txt > dmel_final_testis_cisnats_n_hprnas.genes.siRNAs.deseq.txt

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#NEW:create a list of cis-nats and hpRNAsm to exclude from merged target analyses in /scratch/ig2486/lai/matches/dmel
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#make bedgraph for all 5'ends apportioned
#awk 'BEGIN{FS=OFS="\t"}($3=="gene"){split($9,a,"\"");print $1"\t"$4-1"\t"$5"\t"a[2]"\tna\t"$7}' dsim_v3_genes_n_all_bookend.gtf > dsim_v3_genes_n_all_bookend_genes.bed
cat <(cut -f1-4 dmel_final_testis_cisnats_new.bed) Dmel_known_hairpins.bed > dmel_final_testis_cisnats_n_hprnas_new.bed 

awk 'BEGIN{FS=OFS="\t"}($3=="gene"){split($9,a,"\"");print $1"\t"$4-1"\t"$5"\t"a[2]"\tna\t"$7}' ../../genomes/dmel/dm6.46.59_n_bookend.gtf > dm6.46.59_n_bookend_genes.bed

module load bedtools/intel/2.29.2
bedtools intersect -wo -a dmel_final_testis_cisnats_n_hprnas_new.bed -b dm6.46.59_n_bookend_genes.bed > dmel_final_testis_cisnats_n_hprnas_new.genes

awk 'BEGIN{FS=OFS="\t"}(FNR==NR){gsub ("\r","",$0); deseq[$1]=$0}(FNR<NR){for (g in deseq){if(index(g,$8"_")==1){print $0"\t"deseq[g]}}}' all.setup.dm_dcr2_be.deseq2 dmel_final_testis_cisnats_n_hprnas_new.genes > dmel_final_testis_cisnats_n_hprnas_new.genes.txt

cp ../../srs/dmel/dmel.2024.seq_1plus.10.dcr2.20mers.realbed2 .
awk 'BEGIN{FS=OFS="\t"}($6=="+")&&(FNR==NR){split($4,a,"-");aplus[$1,$2]+=a[1]}($6=="-")&&(FNR==NR){split($4,a,"-");aminus[$1,$3-1]+=a[1]}(FNR<NR){p=0;m=0;for (i=$2;i<=$3;i++){p+=aplus[$1,i];m+=aminus[$1,i]};print $0"\t"p"\t"m}' dmel.2024.seq_1plus.10.dcr2.20mers.realbed2 dmel_final_testis_cisnats_n_hprnas_new.genes.txt > dmel_final_testis_cisnats_n_hprnas_new.genes.siRNAs.txt

#awk 'BEGIN{FS=OFS="\t"}($6=="+")&&(FNR==NR){split($4,a,"-");aplus[$1,$2]+=a[1]}($6=="-")&&(FNR==NR){split($4,a,"-");aminus[$1,$3-1]+=a[1]}(FNR<NR){p=0;m=0;for (i=$2;i<=$3;i++){p+=aplus[$1,i];m+=aminus[$1,i]};print $0"\t"p"\t"m}'  dmel_final_testis_cisnats_n_hprnas_new.genes.siRNAs.txt > dmel_final_testis_cisnats_n_hprnas_new.genes.siRNAs.deseq.txt

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#merged targets analyses
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#merge before R with ecdf_siRNAs_in_dcr2_mut_targeting_rules_merged_and_w_self_as.R
for abund in 0; do awk -v abund=$abund 'BEGIN{FS=OFS="\t"}($7>abund){gsub ("\r","",$0); split(FILENAME,f,"col.xls.2."); print $0"\t"substr(f[2],1,2)}' *.all.txt   > dmel.all_targets.$abund.xls; done
#merge target list after R with ecdf_siRNAs_in_dcr2_mut_targeting_rules_merged_and_w_self_as.R:
awk 'BEGIN{FS=OFS="\t";print "genes_dcr\tgenes_dcr_fc\tgenes_dcr_p\tgenes_dcr_sirna_ab\tgenes_dcr_sirna"}(FNR>1){n=split(FILENAME,a,".");print "g2-g"a[5]+1"\t"$0}' dmel.all_targets.0.xls.16.targets.txt dmel.all_targets.0.xls.17.targets.txt dmel.all_targets.0.xls.18.targets.txt dmel.all_targets.0.xls.19.targets.txt > dmel.merged_g2g17_g2g20_clean_targets.txt


#dmel only: add dG for central nucleotides:
python3 ./make.4mers.py > 4mers.txt
module load viennarna/2.6.3
awk '{comp="";for (i=4;i>=1;i--){if(substr($1,i,1)=="A"){comp=comp"U"};if(substr($1,i,1)=="U"){comp=comp"A"};if(substr($1,i,1)=="G"){comp=comp"C"};if(substr($1,i,1)=="C"){comp=comp"G"}};print $1; print comp}' 4mers.txt | RNAduplex | awk '{gsub (" ","",$0);n=split ($0,a,"(");print substr(a[n],1,length(a[n])-1)}' > 4mers.dG.txt

paste 4mers.txt 4mers.dG.txt | awk '{gsub("U","T",$0);print}' > 4mers.dG.Ts.txt

#awk 'BEGIN{FS=OFS="\t";print "genes_dcr\tgenes_dcr_fc\tgenes_dcr_p\tgenes_dcr_sirna_ab\tgenes_dcr_sirna"}(FNR>1){n=split(FILENAME,a,".");print "g2-g"a[5]+1"\t"$0}' dmel.all_targets.0.xls.1?.targets.txt > dmel.merged_g2g12_g2g20_clean_targets.txt

#merged targets analyses
#for abund in 1; do awk -v abund=$abund 'BEGIN{FS=OFS="\t"}($7>abund)&&(FILENAME!~/ctrl/){gsub ("\r","",$0); split(FILENAME,f,"col.xls."); print $0"\t"substr(f[2],1,length(f[2])-4)}($7>abund)&&(FILENAME~/ctrl/){gsub ("\r","",$0); split(FILENAME,f,"col.xls."); print $0"\t"substr(f[2],1,length(f[2])-4)"_ctrl"}' *.txt   > dmel.all_targets.$abund.xls; done

#merge regulated targets
#awk 'BEGIN{FS=OFS="\t";print "pairing\tgene\tlog2FC_in_dcr2\tpvalue\tsiRNA_abundance"}(FILENAME!~/targets/){deg_ch[$1":"$2"-"$3":"$6]=deg_ch[$1":"$2"-"$3":"$6]","$4;deg_info[$1":"$2"-"$3":"$6]=deg_info[$1":"$2"-"$3":"$6]","$5}(FILENAME~/targets/)&&(FNR>1){gsub ("\r","",$0); n=split(FILENAME,f,"."); if(f[n-3]=="all"){degch="";deginfo="";title="g"f[n-5]"-g"(f[n-4]+1)"-perfect"; for(i=5;i<=NF;i++){n=split($i,a,";");degch=degch","deg_ch[a[n]];deginfo=deginfo","deg_info[a[n]]}; print title"\t"degch"\t"deginfo"\t"$0}}' *.all.m.1.d *.targets.txt   > all.dmel.targets.alldeg.xls

#awk 'BEGIN{FS=OFS="\t";print "pairing\tgene\tlog2FC_in_dcr2\tpvalue\tsiRNA_abundance"}(FILENAME!~/targets/){deg_ch[$1":"$2"-"$3":"$6]=deg_ch[$1":"$2"-"$3":"$6]","$4;deg_info[$1":"$2"-"$3":"$6]=deg_info[$1":"$2"-"$3":"$6]","$5}(FILENAME~/targets/)&&(FNR>1){gsub ("\r","",$0); n=split(FILENAME,f,"."); if(f[n-3]=="all"){degch="";deginfo="";title="g"f[n-5]"-g"(f[n-4]+1)"-perfect"; for(i=5;i<=NF;i++){n=split($i,a,";");degch=degch","deg_ch[a[n]];deginfo=deginfo","deg_info[a[n]]}; print title"\t"degch"\t"deginfo"\t"$0}}' *.all_app.m.1.d *.targets.txt   > all.dmel.targets.allappdeg.xls

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#NEW: merged targets analyses with gN
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#merge before R with ecdf_siRNAs_in_dcr2_mut_targeting_rules_merged_and_w_self_as.R
for abund in 0; do awk -v abund=$abund 'BEGIN{FS=OFS="\t"}($7>abund){gsub ("\r","",$0); split(FILENAME,f,"col.xls."); print $0"\t"substr(f[2],3,2)"\t"substr(f[2],1,1)}' *.all.txt   > dmel.all_targets_w_gN.$abund.xls; done
#merge target list after R with ecdf_siRNAs_in_dcr2_mut_targeting_rules_merged_and_w_self_as.R:
awk 'BEGIN{FS=OFS="\t";print "genes_dcr\tgenes_dcr_fc\tgenes_dcr_p\tgenes_dcr_sirna_ab\tgenes_dcr_sirna"}(FNR>1){n=split(FILENAME,a,".");print "g2-g"a[5]+1"\t"$0}' dmel.all_targets.0.xls.16.targets.txt dmel.all_targets.0.xls.17.targets.txt dmel.all_targets.0.xls.18.targets.txt dmel.all_targets.0.xls.19.targets.txt > dmel.merged_g2g17_g2g20_clean_targets.txt

#awk 'BEGIN{FS=OFS="\t";print "genes_dcr\tgenes_dcr_fc\tgenes_dcr_p\tgenes_dcr_sirna_ab\tgenes_dcr_sirna"}(FNR>1){n=split(FILENAME,a,".");print "g2-g"a[5]+1"\t"$0}' dmel.all_targets.0.xls.1?.targets.txt > dmel.merged_g2g12_g2g20_clean_targets.txt

#merged targets analyses
#for abund in 1; do awk -v abund=$abund 'BEGIN{FS=OFS="\t"}($7>abund)&&(FILENAME!~/ctrl/){gsub ("\r","",$0); split(FILENAME,f,"col.xls."); print $0"\t"substr(f[2],1,length(f[2])-4)}($7>abund)&&(FILENAME~/ctrl/){gsub ("\r","",$0); split(FILENAME,f,"col.xls."); print $0"\t"substr(f[2],1,length(f[2])-4)"_ctrl"}' *.txt   > dmel.all_targets.$abund.xls; done

#merge regulated targets
#awk 'BEGIN{FS=OFS="\t";print "pairing\tgene\tlog2FC_in_dcr2\tpvalue\tsiRNA_abundance"}(FILENAME!~/targets/){deg_ch[$1":"$2"-"$3":"$6]=deg_ch[$1":"$2"-"$3":"$6]","$4;deg_info[$1":"$2"-"$3":"$6]=deg_info[$1":"$2"-"$3":"$6]","$5}(FILENAME~/targets/)&&(FNR>1){gsub ("\r","",$0); n=split(FILENAME,f,"."); if(f[n-3]=="all"){degch="";deginfo="";title="g"f[n-5]"-g"(f[n-4]+1)"-perfect"; for(i=5;i<=NF;i++){n=split($i,a,";");degch=degch","deg_ch[a[n]];deginfo=deginfo","deg_info[a[n]]}; print title"\t"degch"\t"deginfo"\t"$0}}' *.all.m.1.d *.targets.txt   > all.dmel.targets.alldeg.xls

#awk 'BEGIN{FS=OFS="\t";print "pairing\tgene\tlog2FC_in_dcr2\tpvalue\tsiRNA_abundance"}(FILENAME!~/targets/){deg_ch[$1":"$2"-"$3":"$6]=deg_ch[$1":"$2"-"$3":"$6]","$4;deg_info[$1":"$2"-"$3":"$6]=deg_info[$1":"$2"-"$3":"$6]","$5}(FILENAME~/targets/)&&(FNR>1){gsub ("\r","",$0); n=split(FILENAME,f,"."); if(f[n-3]=="all"){degch="";deginfo="";title="g"f[n-5]"-g"(f[n-4]+1)"-perfect"; for(i=5;i<=NF;i++){n=split($i,a,";");degch=degch","deg_ch[a[n]];deginfo=deginfo","deg_info[a[n]]}; print title"\t"degch"\t"deginfo"\t"$0}}' *.all_app.m.1.d *.targets.txt   > all.dmel.targets.allappdeg.xls
