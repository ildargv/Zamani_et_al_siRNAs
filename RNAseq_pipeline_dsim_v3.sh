#prep of rRNA filter
cat *.fasta > dsim_dmel_rRNA.fa
bowtie-build dsim_dmel_rRNA.fa dsim_dmel_rRNA
bowtie2-build dsim_dmel_rRNA.fa dsim_dmel_rRNA

#getting data from NCBI
module load sratoolkit/3.0.0
while read line; do   
  fastq-dump --split-3 --outdir . $line
done < NEE2021_PlosGenet2023_SRR.txt

#unzip in folders (e.g., AVITI)
for i in $(find -name "*.gz"); do echo $i; mv $i .; done
for i in $(ls *.gz); do echo $i; /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch  "gzip -dk $i"; done

#unzip
for i in $(ls *.fastq.gz); do echo $i; si=${i/_L001-ds*/}; /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch  "gzip -dk $i"; done

#remove rrna using dmel and dsim rRNA from Silva database
module load bowtie2/2.4.4
for i in $(ls *_R1.fastq); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "bowtie2 -x /scratch/ig2486/lai/genomes/rRNA/dsim_dmel_rRNA -1 $i -2 ${i/_R1/_R2} --very-fast -k 1 --no-mixed --no-discordant --un-conc $i.x_rRNA.fq -p 8 -S /dev/null 2> $i.x_rRNA.1.fq.log; InputReads=\`head -2 $i.x_rRNA.1.fq.log | tail -1 | awk '{print \$1}'\`; rRNAReads=\`head -4 $i.x_rRNA.1.fq.log | tail -1 | awk '{print \$1}'\`; echo -e \"total_input_reads:\t\${InputReads}\" > $i.x_rRNA.1.fq.log; echo -e \"rRNA_reads:\t\${rRNAReads}\" >> $i.x_rRNA.1.fq.log"; done
module load bowtie2/2.4.4
for i in $(ls *_1.fastq); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "bowtie2 -x /scratch/ig2486/lai/genomes/rRNA/dsim_dmel_rRNA -1 $i -2 ${i/_1.fastq/_2.fastq} --very-fast -k 1 --no-mixed --no-discordant --un-conc $i.x_rRNA.fq -p 8 -S /dev/null 2> $i.x_rRNA.1.fq.log; InputReads=\`head -2 $i.x_rRNA.1.fq.log | tail -1 | awk '{print \$1}'\`; rRNAReads=\`head -4 $i.x_rRNA.1.fq.log | tail -1 | awk '{print \$1}'\`; echo -e \"total_input_reads:\t\${InputReads}\" > $i.x_rRNA.1.fq.log; echo -e \"rRNA_reads:\t\${rRNAReads}\" >> $i.x_rRNA.1.fq.log"; done

#align with STAR
module load star/intel/2.7.11a
for i in $(find . -maxdepth 1 -name "*.x_rRNA.1.fq"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_120h.sbatch "STAR \
 --runMode alignReads \
 --limitOutSAMoneReadBytes 1000000 \
 --genomeDir /scratch/ig2486/lai/genomes/dsim_v3/STAR_index_all_bookend \
 --readFilesCommand cat \
 --readFilesIn $i ${i/.x_rRNA.1./.x_rRNA.2.} \
 --runThreadN 8 \
 --outFilterScoreMin 0 \
 --outFilterScoreMinOverLread 0.72 \
 --outFilterMatchNmin 0 \
 --outFilterMatchNminOverLread 0.72 \
 --outFilterMultimapScoreRange 1 \
 --outFilterMultimapNmax -1 \
 --outFilterMismatchNmax 10 \
 --outFilterMismatchNoverLmax 0.05 \
 --alignIntronMax 0 \
 --alignIntronMin 21 \
 --outFilterIntronMotifs None \
 --genomeLoad NoSharedMemory \
 --outFileNamePrefix $i.star_all_be. \
 --outSAMunmapped None \
 --outReadsUnmapped Fastx \
 --outSJfilterReads Unique \
 --seedSearchStartLmax 20 \
 --seedSearchStartLmaxOverLread 1.0 \
 --chimSegmentMin 0 2>&1 1> $i.star_all_be.log"; done
module load star/intel/2.7.11a
for i in $(find . -maxdepth 1 -name "*.x_rRNA.1.fq"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_120h.sbatch "STAR \
 --runMode alignReads \
 --limitOutSAMoneReadBytes 1000000 \
 --genomeDir /scratch/ig2486/lai/genomes/dsim_v3/STAR_index_all_bookend_rmsk \
 --readFilesCommand cat \
 --readFilesIn $i ${i/.x_rRNA.1./.x_rRNA.2.} \
 --runThreadN 8 \
 --outFilterScoreMin 0 \
 --outFilterScoreMinOverLread 0.72 \
 --outFilterMatchNmin 0 \
 --outFilterMatchNminOverLread 0.72 \
 --outFilterMultimapScoreRange 1 \
 --outFilterMultimapNmax -1 \
 --outFilterMismatchNmax 10 \
 --outFilterMismatchNoverLmax 0.05 \
 --alignIntronMax 0 \
 --alignIntronMin 21 \
 --outFilterIntronMotifs None \
 --genomeLoad NoSharedMemory \
 --outFileNamePrefix $i.star_all_be_rmsk. \
 --outSAMunmapped None \
 --outReadsUnmapped Fastx \
 --outSJfilterReads Unique \
 --seedSearchStartLmax 20 \
 --seedSearchStartLmaxOverLread 1.0 \
 --chimSegmentMin 0 2>&1 1> $i.star_all_be_rmsk.log"; done

#processing sam file
module load samtools/intel/1.14
for file in $(find . -maxdepth 1 -name "*.Aligned.out.sam"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "samtools view -@ 8 -b -f0x2 $file | samtools sort -@ 8 - -T $file.tmp -o ${file/.Aligned.out.sam/}.sorted.bam; samtools index ${file/.Aligned.out.sam/}.sorted.bam"; done

#calculate the number of all mapped reads from bam
#module load bedtools/2.26.0
#for i in $(find . -maxdepth 1 -name "*.bam"); do /home/ildar.gainetdinov-umw/common/pipelines/ms_short_64G "bedtools bamtobed -bed12 -tag NH -i $i | awk -v f=$i '{a[\$4]++}END{for (j in a){total++};print f\"\\t\"total/2}' > $i.all.mapped.reads.txt"; done
#cat *.all.mapped.reads.txt > all.mapped.reads.xls

#make bedgraphs (normalized coverage for uniquely mapping reads)
module load bioinformatics/20251223
for i in $(find . -name "*_R1.fastq.x_rRNA.1.fq.star_all_be_rmsk.sorted.bam"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "bedtools bamtobed -bed12 -tag NH -i $i | awk 'BEGIN{FS=OFS=\"\\t\"}(\$5==1){if(substr(\$4,length(\$4))==1){\$6=(\$6==\"+\"?\"-\":\"+\")}; print \$0}' > $i.unique.bed12; normscale=\$(awk '{a[\$4]++}END{for (j in a){total++};print 2000000/total}' $i.unique.bed12); bedtools genomecov -scale \$normscale -split -bg -strand + -i $i.unique.bed12 -g /scratch/ig2486/lai/genomes/dsim_v3/Drosophila_simulans_v3.genome > $i.plus; bedtools genomecov -scale \$normscale -split -bg -strand - -i $i.unique.bed12 -g /scratch/ig2486/lai/genomes/dsim_v3/Drosophila_simulans_v3.genome > $i.temp; awk '{print \$1\"\\t\"\$2\"\\t\"\$3\"\\t-\"\$4}' $i.temp > $i.minus ;cat $i.plus $i.minus | sort -k1,1 -k2,2n > $i.bedgraph; rm $i.minus $i.plus $i.temp $i.unique.bed12"; done

#convert bedgraphs to bigWigs
#for i in $(ls *.bedgraph); do /home/ildar.gainetdinov-umw/common/pipelines/ms_short_64G "awk '(\$4>0)' $i > $i.plus; awk '(\$4<0)' $i > $i.minus; /home/ildar.gainetdinov-umw/common/pipelines/piPipes/bin/bedGraphToBigWig $i.plus /home/ildar.gainetdinov-umw/data/lai/genomes/dmel/dm6.genome $i.plus.bigWig; /home/ildar.gainetdinov-umw/common/pipelines/piPipes/bin/bedGraphToBigWig $i.minus /home/ildar.gainetdinov-umw/data/lai/genomes/dmel/dm6.genome $i.minus.bigWig; rm $i.plus $i.minus"; done
#for i in $(ls *.bedgraph); do /home/ildar.gainetdinov-umw/common/pipelines/ms_short_64G "awk '(\$4>0)' $i > $i.plus; awk '(\$4<0)' $i > $i.minus; /home/ildar.gainetdinov-umw/common/pipelines/piPipes/bin/bedGraphToBigWig $i.plus /home/ildar.gainetdinov-umw/data/lai/genomes/dsim_v3/Drosophila_simulans_v3.genome $i.plus.bigWig; /home/ildar.gainetdinov-umw/common/pipelines/piPipes/bin/bedGraphToBigWig $i.minus /home/ildar.gainetdinov-umw/data/lai/genomes/dsim_v3/Drosophila_simulans_v3.genome $i.minus.bigWig; rm $i.plus $i.minus"; done

StringTie
========
module load bioinformatics/20251223
for i in $(find . -maxdepth 1 -name "*.star_all_be.sorted.bam"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "stringtie $i --rf -b $i.ctab_ds_al_be_ -p 8 -G /scratch/ig2486/lai/genomes/dsim_v3/dsim_v3_genes_n_all_bookend.gtf -A $i.gene_abund.tab_ds_al_be_ -e"; done

module load bioinformatics/20251223
for i in $(find . -maxdepth 1 -name "*.star_all_be_rmsk.sorted.bam"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "stringtie $i --rf -b $i.ctab_ds_al_be_ -p 8 -G /scratch/ig2486/lai/genomes/dsim_v3/dsim_v3_genes_n_all_bookend_n_nonoverlap_tes.gtf -A $i.gene_abund.tab_ds_al_be_te_ -e"; done

#get 2reps mean per transcript data
#awk 'BEGIN{FS=OFS="\t"}(FNR>1){total[$6]+=$12;num[$6]++;gene[$6]=$9;name[$6]=$10;genetotal[$9]+=$12}END{for (t in total){if (genetotal[gene[t]]==0){genetotal[gene[t]]=1};print t"\t"total[t]/num[t]"\t"gene[t]"\t"name[t]"\t"total[t]/genetotal[gene[t]]"\t"genetotal[gene[t]]/num[t]}}' wXD1*.ctab_ds_al_be_t_data.ctab > wxD1.transcript_FPKM_2reps

HTSeq quantify. Dsim - stranded dUTP-based
========
module load htseq/0.13.5
for i in $(find . -maxdepth 1 -name "*.star_all_be.sorted.bam"); do i=${i:2};  /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_24h.sbatch "htseq-count -f bam -r pos -s reverse -t exon -i gene_id -m union $i /scratch/ig2486/lai/genomes/dsim_v3/dsim_v3_genes_n_all_bookend.gtf > $i.htseq"; done

for i in $(find . -maxdepth 1 -name "*.star_all_be_rmsk.sorted.bam"); do i=${i:2};  /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_24h.sbatch "htseq-count -f bam -r pos -s reverse -t exon -i gene_id -m union $i /scratch/ig2486/lai/genomes/dsim_v3/dsim_v3_genes_n_all_bookend_n_nonoverlap_tes.gtf > $i.htseq"; done

awk 'BEGIN{FS=OFS="\t"}(FNR==NR){names[$1]=$2}(FNR<NR)&&($1!~/__/){if(names[$1]!="."){$1=$1"_"names[$1]}; print > FILENAME".names"}(FNR<NR)&&($1~/__/){print > FILENAME".names"}' /scratch/ig2486/lai/genomes/dsim_v3/dm6_lifted_dsimv3_single_gene_name.txt *.htseq

#awk 'BEGIN{FS=OFS="\t"}(FNR==NR){names[$1]=$3}(FNR<NR)&&($1!~/__/){$1=names[$1]; print > FILENAME".names"}(FNR<NR)&&($1~/__/){print > FILENAME".names"}' /scratch/ig2486/lai/genomes/dmel/dm6.46.59_n_bookend.gtf.gtn *.htseq

#merge dcr-2 and ago2 data
#awk 'BEGIN{FS=OFS="\t"}(FNR==NR)&&(FNR>1){gsub("\r","",$0);ago2[$1]=$0}(FNR<NR)&&(FNR>1)&&(ago2[$1]!=""){print ago2[$1]"\t"$0}' res.setup.dm_ago2.deseq2 res.setup.dm_dcr2.deseq2 > res.dm.deseq2

#awk 'BEGIN{FS=OFS="\t"}(FNR==NR)&&(FNR>1){gsub("\r","",$0);ago2[$1]=$0}(FNR<NR)&&(FNR>1)&&(ago2[$1]!=""){print ago2[$1]"\t"$0}' all.setup.dm_ago2.deseq2 all.setup.dm_dcr2.deseq2 > all.dm.deseq2

#awk 'BEGIN{FS=OFS="\t"}(FNR==NR)&&(FNR>1){gsub("\r","",$0);ago2[$1]=$0}(FNR<NR)&&(FNR>1)&&(ago2[$1]!=""){print ago2[$1]"\t"$0}' res.setup.ds_ago2.deseq2 res.setup.ds_dcr2.deseq2 > res.ds.deseq2

#awk 'BEGIN{FS=OFS="\t"}(FNR==NR)&&(FNR>1){gsub("\r","",$0);ago2[$1]=$0}(FNR<NR)&&(FNR>1)&&(ago2[$1]!=""){print ago2[$1]"\t"$0}' all.setup.ds_ago2.deseq2 all.setup.ds_dcr2.deseq2 > all.ds.deseq2
