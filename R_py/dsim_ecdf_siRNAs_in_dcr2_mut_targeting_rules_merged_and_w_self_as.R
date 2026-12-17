
ctrl<-read.table("all.setup.dcr2.all_bookend_rmsk.deseq2",sep='\t',header=F,dec='.', stringsAsFactors=F,quote = "")
ctrl<-ctrl[!is.na( ctrl[,7]),c(1,3,7)]

cisnats_n_hprnas<-read.table("dsim_final_testis_cisnats_n_hprnas.genes.txt",sep='\t',header=F,dec='.', stringsAsFactors=F,quote = "")

files<-list.files(path = '.', pattern = "xls$", full.names = T)
for (f in 1:length(files)){
  dcr_raw<-read.table(files[f],sep='\t',header=F,dec='.', stringsAsFactors=F,quote = "")
  dcr<-dcr_raw[!(dcr_raw[,2] %in% unique(cisnats_n_hprnas[,16])),]
  for (mtch in unique(dcr[,25]))
  {
    genes_dcr<-c()
    genes_dcr_fc<-c()
    genes_dcr_p<-c()
    genes_dcr_sirna_ab<-c()
    genes_dcr_sirna<-c()
    gene_num_dcr=0
    for (gene in unique(dcr[dcr[,25]==mtch,2])){
      use=1
      for (pairing in unique(dcr[dcr[,2]==gene,25])){
        if (pairing>mtch){use=0}
      }
      if (use==1){
        gene_num_dcr=gene_num_dcr+1
        genes_dcr[gene_num_dcr]=gene
        genes_dcr_fc[gene_num_dcr]<-unique(dcr[dcr[,2]==gene,3])
        genes_dcr_p[gene_num_dcr]<-unique(dcr[dcr[,2]==gene,4])
        sirnas=unique(dcr[dcr[,2]==gene & dcr[,25]==mtch,5])
        if (length(sirnas)>0)
        {for (sirna in sirnas){
          genes_dcr_sirna[gene_num_dcr]<-paste0(genes_dcr_sirna[gene_num_dcr],"\t",unique(dcr[dcr[,5]==sirna & dcr[,2]==gene,25]),",",unique(dcr[dcr[,5]==sirna & dcr[,2]==gene,5]),",",unique(dcr[dcr[,5]==sirna & dcr[,2]==gene,7]),unique(dcr[dcr[,5]==sirna & dcr[,2]==gene,24]))
        }}
        genes_dcr_sirna_ab[gene_num_dcr]<-sum (unique(dcr[dcr[,2]==gene & dcr[,25]==mtch,c(2,5,7)])$V7)
      }
    }
    
    nosite<- ctrl[which (!(ctrl[,1] %in% genes_dcr)),2]
    pdf (paste(files[f],".",mtch,".pdf",sep=""),width = 10,height = 10)
    plot(ecdf(rep(0,1)), col="NA", lwd=3, xlim=range(-2,2), ylim = c(0,1), ylab =" Cumulative fraction", xlab = "log2 change mut / control", main ="Change in steady-state level of transcripts", cex.lab = 1.5, cex.axis = 1.5, tck = 0.02, xaxs="i", bty ="n", verticals = T, do.points=FALSE)
    lines(ecdf(nosite), col="black", lwd=2, verticals = T, do.points=FALSE)
    
    cols=c("red","orange","yellow","green","cyan","blue","magenta")
    
    num=0
    pv<-c()
    for(abund in c(0,5,10,20,50,100,200)){
      num=num+1
      dat<-genes_dcr_fc[which(genes_dcr_sirna_ab>abund)]
      if (length(dat)>0) {
        lines(ecdf(dat), col=cols[num], lwd=2, verticals = T, do.points=FALSE)
        pv[num]<-ks.test(nosite,dat,alternative = "greater")$p.value
      }
    }
    legend("bottomright",legend = c(paste (">0ppm",length(genes_dcr_fc[which(genes_dcr_sirna_ab>0)]), round(pv[1], digits = 4), sep=", "),paste (">5ppm",length(genes_dcr_fc[which(genes_dcr_sirna_ab>5)]), round(pv[2], digits = 4), sep=", "),paste (">10ppm",length(genes_dcr_fc[which(genes_dcr_sirna_ab>10)]), round(pv[3], digits = 4), sep=", "),paste (">20ppm",length(genes_dcr_fc[which(genes_dcr_sirna_ab>20)]), round(pv[4], digits = 4), sep=", "),paste (">50ppm",length(genes_dcr_fc[which(genes_dcr_sirna_ab>50)]), round(pv[5], digits = 4), sep=", "),paste (">100ppm",length(genes_dcr_fc[which(genes_dcr_sirna_ab>100)]), round(pv[6], digits = 4), sep=", "),paste (">200ppm",length(genes_dcr_fc[which(genes_dcr_sirna_ab>200)]), round(pv[7], digits = 4), sep=", ")),cex=1,lty=rep(1,7), lwd=rep(3,16),col=cols)
    
    dev.off()
    
  }
}
