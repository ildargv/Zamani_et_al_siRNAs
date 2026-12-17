#create list of antisense sequences of all transcripts from all genes that are derepressed by >2-fold in dcr2 mutant
awk 'BEGIN{FS=OFS="\t"}(FILENAME=="all.setup.dm_dcr2_be.deseq2")&&($NF!="NA\r"){gsub("\r","",$0);change[$1]=$3"\t"$NF}(FILENAME~/dm6.46.59_n_bookend.gtf.gtn/)&&(change[$1"_"$2]!=""){gene[$3]=$1"_"$2}(FILENAME~/dm6.46.59_n_bookend.gtf.fasta.fa.as/)&&(FNR%2==1){split(substr($1,2),a," "); transcript=a[1]; if(gene[transcript]!=""){gsub(" ",";",$0);print transcript"\t"gene[transcript]"\t"change[gene[transcript]]"\t"substr($1,2); getline;print}}' all.setup.dm_dcr2_be.deseq2 /scratch/ig2486/lai/genomes/dmel/dm6.46.59_n_bookend.gtf.gtn /scratch/ig2486/lai/genomes/dmel/dm6.46.59_n_bookend.gtf.fasta.fa.as > dmel_dcr2_be_all_FClog2.txt

#find all gX-g(X+Y-1) matches for siRNAs from dmel.2024.seq_1plus.10.dcr2.20mers.realbed2.annot_all.col.xls (see SmallRNAseq_pipeline_dmel_srs_assign_n_annotate_siRNAs.sh)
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

#merge before R with dmel_ecdf_siRNAs_in_dcr2_mut_targeting_rules_merged_and_w_self_as.R
for abund in 0; do awk -v abund=$abund 'BEGIN{FS=OFS="\t"}($7>abund){gsub ("\r","",$0); split(FILENAME,f,"col.xls.2."); print $0"\t"substr(f[2],1,2)}' *.all.txt   > dmel.all_targets.$abund.xls; done
#merge target list after R with dmel_ecdf_siRNAs_in_dcr2_mut_targeting_rules_merged_and_w_self_as.R:
awk 'BEGIN{FS=OFS="\t";print "genes_dcr\tgenes_dcr_fc\tgenes_dcr_p\tgenes_dcr_sirna_ab\tgenes_dcr_sirna"}(FNR>1){n=split(FILENAME,a,".");print "g2-g"a[5]+1"\t"$0}' dmel.all_targets.0.xls.16.targets.txt dmel.all_targets.0.xls.17.targets.txt dmel.all_targets.0.xls.18.targets.txt dmel.all_targets.0.xls.19.targets.txt > dmel.merged_g2g17_g2g20_clean_targets.txt

#add dG for central nucleotides:
python3 ./make.4mers.py > 4mers.txt
module load viennarna/2.6.3
awk '{comp="";for (i=4;i>=1;i--){if(substr($1,i,1)=="A"){comp=comp"U"};if(substr($1,i,1)=="U"){comp=comp"A"};if(substr($1,i,1)=="G"){comp=comp"C"};if(substr($1,i,1)=="C"){comp=comp"G"}};print $1; print comp}' 4mers.txt | RNAduplex | awk '{gsub (" ","",$0);n=split ($0,a,"(");print substr(a[n],1,length(a[n])-1)}' > 4mers.dG.txt
paste 4mers.txt 4mers.dG.txt | awk '{gsub("U","T",$0);print}' > 4mers.dG.Ts.txt