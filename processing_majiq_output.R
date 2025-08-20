library(data.table)
library(BSgenome.Hsapiens.UCSC.hg38 )
library(dplyr)
library(org.Hs.eg.db)
library(ggplot2)
library(stringr)

hg38 = BSgenome.Hsapiens.UCSC.hg38
path = '~/Dropbox/Splicing_analyses/new_MAJIQ/siScr_v_siTDP/'

out.path = '~/Dropbox/Splicing_analyses/Tables/splice_junctions/'
files = list.files(path) 
files = files[grep(pattern = 'tsv|txt|xlsx|pdf|csv|log|voila|combined', x = files, invert = T)]
#tsvfiles = list.files(path = path, pattern = 'tsv')
#files = "siScr_v_siTDP"

for (my_n in 1:length(files)){
  my_file = files[my_n]
  print(my_file)
  #data = data.frame(fread(paste0(path, my_file, '/', my_file)))
  data = data.frame(fread(paste0(path, my_file)))
  
  keeps = c("gene_name", 
            "lsv_id",
            colnames(data)[7],
            colnames(data)[8],
            "de_novo_junctions",
            "strand",
            "seqid",
            "junctions_coords")
  subdata = data[, keeps]
  
  
  get_de_junctions = function(my_line, control_name, treat_name){
    my_line = data.frame(my_line)
    my_type = unlist(strsplit(x = my_line$lsv_id, split = ':'))[2]
    junctions = data.frame(gene_names = rep(my_line$gene_name, as.numeric(my_line$num_junctions)),
                           lsv_id = rep(my_type, as.numeric(my_line$num_junctions) ),
                           seqnames = rep(my_line$seqid, as.numeric(my_line$num_junctions)),
                           strand = rep(my_line$strand, as.numeric(my_line$num_junctions)), stringsAsFactors = F)
    
    my_lists = c(control_name, 
                 treat_name, 
                 "mean_dpsi_per_lsv_junction",
                 "probability_changing",
                 "probability_non_changing",
                 "de_novo_junctions",
                 "junctions_coords")
    for (i in 1:length(my_lists)){
      my_splits =  unlist(strsplit(my_line[, my_lists[i]], split = ';'))
      junctions = cbind(junctions, my_splits)
    }
    colnames(junctions) = c('gene_names', 'lsv_id', 'seqnames', 'strand', my_lists)
    #de.novo = which(junctions$de_novo_junctions == '1')
    #junctions= junctions[de.novo,]
    if (dim(junctions)[1] > 0){
      hits = which(as.numeric(junctions$probability_changing)>0.9 & abs(as.numeric(junctions$mean_dpsi_per_lsv_junction)) > 0.1)
      return(junctions[hits,])
    }
    
  }
  
  get_all_junctions = function(my_line, control_name, treat_name){
    my_line = data.frame(my_line)
    my_type = unlist(strsplit(x = my_line$lsv_id, split = ':'))[2]
    junctions = data.frame(gene_names = rep(my_line$gene_name, as.numeric(my_line$num_junctions)),
                           lsv_id = rep(my_type, as.numeric(my_line$num_junctions) ),
                           seqnames = rep(my_line$seqid, as.numeric(my_line$num_junctions)),
                           strand = rep(my_line$strand, as.numeric(my_line$num_junctions)), stringsAsFactors = F)
    
    my_lists = c(control_name, 
                 treat_name, 
                 "mean_dpsi_per_lsv_junction",
                 "probability_changing",
                 "probability_non_changing",
                 "de_novo_junctions",
                 "junctions_coords")
    for (i in 1:length(my_lists)){
      my_splits =  unlist(strsplit(my_line[, my_lists[i]], split = ';'))
      junctions = cbind(junctions, my_splits)
    }
    colnames(junctions) = c('gene_names', 'lsv_id', 'seqnames', 'strand', my_lists)
   if (dim(junctions)[1] > 0){
      return(junctions)
    }
    
  }
  
  all_splice_changes = data.frame()
  
  for (i in 1:dim(data)[1]){
    line_res = get_de_junctions(my_line = data[i, ], control_name = colnames(data)[7], treat_name = colnames(data)[8])
    all_splice_changes = rbind(all_splice_changes, line_res)
    print(i)
  }
  
  full_splice_table = data.frame()
  for (i in 1:dim(data)[1]){
    line_res = get_all_junctions(my_line = data[i, ], control_name = colnames(data)[7], treat_name = colnames(data)[8])
    full_splice_table = rbind(full_splice_table, line_res)
    print(i)
  }
  full_splice_table$mean_dpsi_per_lsv_junction = as.numeric(full_splice_table$mean_dpsi_per_lsv_junction)
  full_splice_table$probability_changing = as.numeric(full_splice_table$probability_changing)
  
  full_splice_table = full_splice_table[which(full_splice_table$probability_changing< 0.9),]
  set.seed(2021)
  

  all_splice_changes = all_splice_changes[order(all_splice_changes$mean_dpsi_per_lsv_junction, decreasing = T),]
  all_splice_changes$seqnames = paste0(all_splice_changes$seqnames)
  all_splice_changes$uscs = paste0(all_splice_changes$seqnames, ":", all_splice_changes$junctions_coords)
  all_splice_changes$start = as.numeric(unlist(strsplit(all_splice_changes$junctions_coords, split = '-')))[2*(1:length(all_splice_changes$gene_names)) - 1]
  all_splice_changes$start_string = paste0(all_splice_changes$seqnames, ':', all_splice_changes$start, '_', all_splice_changes$strand)
  all_splice_changes$end = as.numeric(unlist(strsplit(all_splice_changes$junctions_coords, split = '-')))[2*(1:length(all_splice_changes$gene_names))]
  all_splice_changes$end_string = paste0(all_splice_changes$seqnames, ':', all_splice_changes$end, '_', all_splice_changes$strand)
  
  all_splice_changes$width = all_splice_changes$end - all_splice_changes$start
  all_splice_changes = all_splice_changes[grep(pattern = '^AC0|^AC1|^AC2|^AL0|^AL1|^AL2|^AL3|^AL4|^AL5|^AL6|^AL7|^AP0|-', x = all_splice_changes$gene_names, invert = T),]
  
  
  sel_changes = names(table(all_splice_changes$uscs))[which(table(all_splice_changes$uscs) == 2)]
  my_keeps = c()
  for (i in 1:length(sel_changes)){
    hits = which(all_splice_changes$uscs == sel_changes[i])
    sel_gene_names = unique(all_splice_changes$gene_names[hits])
    sel_lsv_id = unique(all_splice_changes$lsv_id[hits])
    print(sel_gene_names)
    if (length(sel_gene_names) == 1 & length(sel_lsv_id) == 2) my_keeps = c(my_keeps, hits)
  }
  
  start_changes = names(table(all_splice_changes$start_string))[which(table(all_splice_changes$start_string) >= 2)]
  start_keeps = c()
  for (i in 1:length(start_changes)){
    hits = which(all_splice_changes$start_string == start_changes[i])
    sel_gene_names = unique(all_splice_changes$gene_names[hits])
    print(sel_gene_names)
    sel_lsv_id = unique(all_splice_changes$lsv_id[hits])
    if (length(sel_gene_names) == 1 & length(sel_lsv_id) >= 1) start_keeps = c(start_keeps, hits)
  }
  
  end_changes = names(table(all_splice_changes$end_string))[which(table(all_splice_changes$end_string) >= 2)]
  end_keeps = c()
  for (i in 1:length(end_changes)){
    hits = which(all_splice_changes$end_string == end_changes[i])
    sel_gene_names = unique(all_splice_changes$gene_names[hits])
    print(sel_gene_names)
    sel_lsv_id = unique(all_splice_changes$lsv_id[hits])
    if (length(sel_gene_names) == 1 & length(sel_lsv_id) >= 1) end_keeps = c(end_keeps, hits)
  }
  
  
  sel_splice_changes = all_splice_changes[my_keeps,]
  start_splice_changes = all_splice_changes[start_keeps,]
  end_splice_changes = all_splice_changes[end_keeps, ]
  
  all_sel_splice_changes = rbind(sel_splice_changes, start_splice_changes, end_splice_changes) %>% unique()
  all_sel_splice_changes = all_sel_splice_changes[order(as.numeric(all_sel_splice_changes[,5]), all_sel_splice_changes[,6], decreasing = c(FALSE, TRUE)),]
  
  
  if (!grepl(pattern = 'chr', x = all_sel_splice_changes$seqnames[1])) all_sel_splice_changes$seqnames = paste0('chr', all_sel_splice_changes$seqnames)
  
  all_sel_splice_changes$start_seq = as.character(getSeq(x = mm10, GRanges(seqnames = all_sel_splice_changes$seqnames, 
                                                                           ranges = IRanges(start = all_sel_splice_changes$start + 1, width = 2),
                                                                           strand = all_sel_splice_changes$strand)))
  
  
  
  all_sel_splice_changes$end_seq = as.character(getSeq(x = mm10, GRanges(seqnames = all_sel_splice_changes$seqnames, 
                                                                         ranges = IRanges(start = all_sel_splice_changes$end - 2, end = all_sel_splice_changes$end -1),
                                                                         strand = all_sel_splice_changes$strand)))
  
  
  my_de_keeps = c()
  
  for (i in 1:length(all_sel_splice_changes$gene_names)){
    if (all_sel_splice_changes$strand[i] == '+'){
      if (all_sel_splice_changes$start_seq[i] == 'GT' & all_sel_splice_changes$end_seq[i] == 'AG') {
        my_de_keeps = c(my_de_keeps, i )
      }
      
    } else if (all_sel_splice_changes$strand[i] == '-'){
      if (all_sel_splice_changes$start_seq[i] == 'AG' & all_sel_splice_changes$end_seq[i] == 'GT') {
        my_de_keeps = c(my_de_keeps, i )
      }
    }
    
  }
  
  
  filtered_all_sel_splice_changes = all_sel_splice_changes[my_de_keeps,]
  filtered_all_sel_splice_changes = filtered_all_sel_splice_changes[order(abs(as.numeric(filtered_all_sel_splice_changes$mean_dpsi_per_lsv_junction)), decreasing = T),]
  filtered_all_sel_splice_changes$Status = ifelse(filtered_all_sel_splice_changes$de_novo_junctions == 1, yes = 'Novel', no = 'Annotated') 
  filtered_all_sel_splice_changes$Status[filtered_all_sel_splice_changes$de_novo_junctions == 1 & filtered_all_sel_splice_changes$mean_dpsi_per_lsv_junction>0.1 & filtered_all_sel_splice_changes[,5] < 0.1] = 'TDP43 linked'
  filtered_all_sel_splice_changes$mean_dpsi_per_lsv_junction = as.numeric(filtered_all_sel_splice_changes$mean_dpsi_per_lsv_junction)
  filtered_all_sel_splice_changes$probability_changing = as.numeric(filtered_all_sel_splice_changes$probability_changing)
  filtered_all_sel_splice_changes$Status = factor(filtered_all_sel_splice_changes$Status, levels = c('Annotated', 'Novel','TDP43 linked'))
  filtered_all_sel_splice_changes =filtered_all_sel_splice_changes[order(filtered_all_sel_splice_changes$Status),]
  
  pdf('~/Diff_Splicing.pdf')
  myplot = ggplot(data = full_splice_table[full_splice_table$probability_changing>0.8,], mapping = aes(x = mean_dpsi_per_lsv_junction, y = probability_changing)) +
    geom_point(colour="grey",pch=21) + 
    geom_jitter(data = filtered_all_sel_splice_changes, mapping = aes(x = mean_dpsi_per_lsv_junction, y = probability_changing, fill=Status),colour="black",pch=21, size=2.5, width = 0.01, height = 0.01) + theme_classic() + 
    ylim(0.8,1.01) + xlim(-1,1) + scale_fill_manual(values = c('cadetblue', "palegreen", 'orange')) +
    theme(aspect.ratio = 1) + ylab('Confidence') + xlab('deltaPSI') + 
    geom_vline(xintercept = -0.1, linetype = 3) + 
    geom_vline(xintercept = 0.1, linetype = 3) + theme(text = element_text(size = 22)) + 
    geom_hline(yintercept = 0.9, linetype = 3) + ggtitle(label = 'Differential Splicing')
  
  
  print(myplot)
  dev.off()
  
  de_novo_hits = which(filtered_all_sel_splice_changes$de_novo_junctions == 1 & as.numeric(filtered_all_sel_splice_changes[,5]) < 0.1)
  canon_hits = which(! c(filtered_all_sel_splice_changes$de_novo_junctions == 1 & as.numeric(filtered_all_sel_splice_changes[,5]) < 0.1))
  
  
  de_novo_sel_splice_changes = filtered_all_sel_splice_changes[de_novo_hits,]
  de_novo_sel_splice_changes = de_novo_sel_splice_changes[order(de_novo_sel_splice_changes[,6], decreasing = T),]
  
  non_de_novo_sel_splice_changes = filtered_all_sel_splice_changes[canon_hits,]

  write.table(x = de_novo_sel_splice_changes, file = paste0(out.path, my_file, '_deNovo_DE_splice_junctions.txt'), append = F, quote = F, sep = '\t', row.names = F, col.names = T)
  write.table(x = non_de_novo_sel_splice_changes, file = paste0(out.path, my_file, '_Annotated_DE_splice_junctions.txt'), append = F, quote = F, sep = '\t', row.names = F, col.names = T)
  
  
}

