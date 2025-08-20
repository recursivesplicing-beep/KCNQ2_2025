#######
####### Code to manually count KCNQ2 and Other misspliced reads
arg = as.numeric(commandArgs(trailingOnly = T))
library(Rsamtools)
library(stringr)
library(seqinr)
library(data.table)
library(ggplot2)
library(tidyr)
library(dplyr)
library(rtracklayer)
library(GenomicFeatures)

get_cigar_detail = function(mystring, char){
  
  #  mystring is a cigar string
  #  char should be either 'M' or 'N' indicating mapping details or intron length
  #  returns values for mapping length or intron length
  
  mapping_chars = c('M',
                    'N',
                    'I',
                    'D',
                    'S',
                    'H',
                    'X',
                    'P')
  alpha_split = unlist(strsplit(x = mystring, split = '[[:alpha:]]'))
  numeric_split = unlist(strsplit(x = gsub('\\d', '', mystring), ''))
  n_count = grep(pattern = 'N', numeric_split)
  if (length(n_count) == 0){
    myinds = which(numeric_split == char)
    myvals = sum(as.numeric(alpha_split[myinds]))
    return(myvals)
  } else {
    mod_counts = c(1, n_count, length(alpha_split))
    new_cigar = ''
    for (i in  1:(length(n_count)+1)){
      myseq = seq(mod_counts[i], mod_counts[i+1], by = 1)
      new_alphas = alpha_split[myseq]
      new_numeric = numeric_split[myseq]
      new_m = sum(as.numeric(new_alphas)[which(new_numeric == 'M')])
      new_cigar = paste0(new_cigar, new_m, 'M')
      if (i != (length(n_count)+1)) {
        new_cigar = paste0(new_cigar,alpha_split[n_count[i]], 'N')
      }
    }
    mystring = new_cigar
    alpha_split = unlist(strsplit(x = mystring, split = '[[:alpha:]]'))
    numeric_split = unlist(strsplit(x = gsub('\\d', '', mystring), ''))
    myinds = which(numeric_split == char)
    myvals = paste0(alpha_split[myinds], collapse = ',')
    return(myvals)
  }
}

split_read_test = function(cigar){
  cig_split = get_cigar_detail(mystring = cigar, char = 'N')
  if (cig_split == 0){
    return(FALSE)
  } else {
    return(TRUE)
  }
}

check_splits = function(cigar){
  myLength = 15
  splits = as.numeric(unlist(strsplit(as.character(get_cigar_detail(mystring = cigar, char = 'M' )), ',')))
  if (all(splits>=myLength)){
    return(TRUE)
  } else {
    return(FALSE)
  }
}


junction_recursive = function(m_splits, n_splits, seqnames, pos, strand, ind, max_ind, myGRanges){
  if (ind > max_ind){
    return(myGRanges)
  } else {
    my_junction = GRanges(seqnames, 
                          ranges = IRanges(start = pos+m_splits[ind],
                                           width = n_splits[ind]),
                          strand= strand)
    new_pos = pos+m_splits[ind]+n_splits[ind]
    new_ind = ind+1
    myGRanges = c(myGRanges, my_junction)
    return(junction_recursive(m_splits = m_splits, n_splits = n_splits, seqnames = seqnames, pos = new_pos, strand = strand, ind = new_ind, max_ind = max_ind, myGRanges = myGRanges))
  }
}


get_junctions = function(query, seqnames, strand){
  cigar = unlist(strsplit(query, '-'))[1]
  pos = as.numeric(unlist(strsplit(query, '-'))[2])
  m_splits = as.numeric(unlist(strsplit(as.character(get_cigar_detail(mystring = cigar, char = 'M' )), ',')))
  n_splits = as.numeric(unlist(strsplit(as.character(get_cigar_detail(mystring = cigar, char = 'N' )), ',')))
  all_junctions = junction_recursive(m_splits = m_splits, n_splits = n_splits, seqnames = seqnames, pos = pos, strand = strand, ind = 1, max_ind = length(n_splits), myGRanges = GRanges())
  return(paste0(all_junctions))
  
}
get_strand = function(flag){
  get_5th = function(a){
    return(as.numeric(intToBits(a))[5])
  }
  myNumbers = lapply(X = flag, FUN = get_5th)
  myStrand = ifelse(test = myNumbers == 0, yes = '+', no = '-')
  return(myStrand)
}


mytable = data.frame()
bam.path = '~/Dropbox (Harvard Team)/TargetALS//'
setwd(bam.path)
bam.files = list.files(bam.path)
bam.files = bam.files[grep(pattern = 'bai', x = bam.files, invert = T)]
bam_names = gsub(pattern = '_sorted.bam', '', bam.files)

my_file_names = bam_names

my_interests = my_file_names
my_choice = my_interests[arg]


bam.files = bam.files[which(my_file_names == my_choice)]
bam_names = bam_names[which(my_file_names == my_choice)]

#KCNQ2 ES: chr20:63439709-63444658
#KCNQ2_WT_Up: chr20:63442532-63444658
#KCNQ2_WT_Down: chr20:63439709-63442405

#STMN2_cryptic: chr8:79611215-79616821
#STMN2_wt: chr8:79611215-79636801

sub_new_junctions = GRanges(seqnames = c(rep('chr20', 3), rep('chr8', 2)),
                            ranges = IRanges(start = c(63439709,
                                                       63442532,
                                                       63439709,
                                                       79611215,
                                                       79611215),
                                             end = c(63444658,
                                                     63444658,
                                                     63442405,
                                                     79616821,
                                                     79636801)),
                            name = c('KCNQ2_Exon_Skip',
                                     'KCNQ2_WT_Up',
                                     'KCNQ2_WT_Down',
                                     'STMN2_cryptic',
                                     'STMN2_wt'),
                            strand = c(rep('-', 3), rep('+', 2)),
                            denovo = c(1,0,0,1,0))

sub_new_junctions = GRanges(as.data.frame(sub_new_junctions))


short_table = data.frame()
for (k in 1:length(bam.files)){
  print(bam.files[k])
  cryptic_splice_junctions = GRanges(sub_new_junctions)
  cryptic_splice_junctions$name = paste0(seqnames(cryptic_splice_junctions), ':', start(cryptic_splice_junctions), '-', end(cryptic_splice_junctions))
  which = cryptic_splice_junctions
  what = c('flag', 'cigar', 'mapq', 'pos', 'rname', 'qname', 'seq')
  flag = scanBamFlag(isPaired = NA, isProperPair = NA, isUnmappedQuery =FALSE,
                     isNotPassingQualityControls = FALSE, isDuplicate = FALSE, isSecondaryAlignment = FALSE)
  param = ScanBamParam(flag = flag, what = what, which = which)
  
  test = scanBam(file = bam.files[k], param = param, asMates = T)
  
  
  ids = cryptic_splice_junctions$name
  myFullTable = data.frame(stringsAsFactors = F)
  
  for (mycheck in 1:length(ids)){
    myLength = length(test[ids[mycheck]]$qname)
    mySubset = test[ids[mycheck]]
    names(mySubset) = NULL
    myMapTable = data.frame(flag = mySubset[[1]]$flag,
                            cigar = mySubset[[1]]$cigar,
                            mapq = mySubset[[1]]$mapq,
                            pos = mySubset[[1]]$pos,
                            rname = as.character(mySubset[[1]]$rname), 
                            qname =  mySubset[[1]]$qname,
                            seq = mySubset[[1]]$seq,
                            stringsAsFactors = F)
    myFullTable = rbind(myFullTable, myMapTable)
  }
  
  rm(test)
  myMapTable = myFullTable
  myLength = length(myMapTable$qname)
  print(paste0('total entries: ', myLength))
  #myMapTable = unique(myMapTable)
  print(paste0('total entries: ', length(myMapTable$flag)))
  intron_check = unlist(lapply(X = myMapTable$cigar, split_read_test))
  print(paste0('total split entries: ', length(which(intron_check))))
  myMapTable = myMapTable[intron_check, ]
  qual_check = myMapTable$mapq >10
  myMapTable = myMapTable[qual_check,]
  split_check = unlist(lapply(X = myMapTable$cigar, check_splits))
  keeps = which(split_check)
  print(paste0('total high quality split entries: ', length(keeps)))
  myMapTable = myMapTable[keeps, ]
  #myMapTable$strand = unlist(lapply(X = myMapTable$flag, get_strand))
  queries = paste0(myMapTable$cigar, '-', myMapTable$pos)
  mapped_junctions = data.frame(range = character(length = 3*length(keeps)), seq = character(length = 3*length(keeps)))
  my_ind_start = 1
  for (j in 1:length(keeps)){
    print(j)
    adds = get_junctions(query = queries[j], seqnames = myMapTable$rname[j], strand = myMapTable$strand[j])
    my_indexes = my_ind_start:(my_ind_start + length(adds) - 1)
    mapped_junctions$range[my_indexes] = adds
    mapped_junctions$seq[my_indexes] =  myMapTable$seq[j]
    my_ind_start = my_ind_start + length(adds)
  }
  mapped_junctions = mapped_junctions[1:(my_ind_start-1),]
  summarized_counts = data.frame(mapped_junctions) %>% group_by(seq, range) %>% summarize(counts = n())
  summarized_counts$Dataset = bam_names[k]
  my_ranges = ids
  summarized_counts = summarized_counts[summarized_counts$range %in% my_ranges ,]
  summarized_counts = summarized_counts %>% group_by(range) %>% summarize(counts = n())
  summarized_counts$Dataset = bam_names[k]
  short_table = rbind(short_table, summarized_counts)
  
}

write.table(short_table, file = paste0('/data/deNovo/', my_choice, '_counts.txt'), append = F, quote = F, sep = '\t', row.names = F, col.names = T)


