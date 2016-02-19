## investigate the alignment problem of ttl pulse and positrack data
##
## when alignment works, the correlation of the interval between ups and positrack is > .985
## we will use this information to try to know where the  aligment problem occurred

args <- commandArgs(TRUE)
session<-args[1]
if(is.na(session)){
  print("Running in interactive mode")
  setwd("/data/projects/vtrack/jp4298/jp4298-18022016-0106/")
  session<-"jp4298-18022016_06"  
}
  
print(session)
up<-read.table(paste(session,"up",sep="."),header=F)
pt<-read.table(paste(session,"positrack",sep="."),header=F)

print(paste("lenght up:",length(up$V1)))
print(paste("length positrack:",length(pt$V1)))

if(length(up$V1)==length(pt$V1)){
  print(paste("length of up and positrack is equal"))
  stop()
} 

if(length(up$V1)>length(pt$V1)){
  print(paste("length of up file is longer than positrack"))
  print(paste(length(up$V1),length(pt$V1)))
  len.diff<-length(up$V1)-length(pt$V1)
  print(paste("Correlation of time intervals after removing",len.diff,"data point in up"))
  s<-seq(1,len.diff)
  r.head<-cor(diff(pt$V1),diff(up$V1[0-s]))
  r.tail<-cor(diff(pt$V1),diff(up$V1[0-length(pt$V1)]+1-s))
  print(paste("r after removing head of up:",r.head))
  print(paste("r after removing tail of up:",r.tail))
  if(r.head>r.tail&r.head>0.98){
    print("removing the head of up file")
    up<-up[0-s]
  }
  if(r.tail>r.head&r.tail>0.98){
    print("removing the tail of up file")
    up<-up[0-(length(up$V1)+1-s)]
  }
  if(r.tail<0.98&&r.head<0.98){
    print("Alignment problem was not at the beginning or end")
    first.prob.index<-min(which(diff(pt$V1)-diff(up$V1[-length(up$V1)]/20)>2.5))
    print(paste("First syncrhonization problem discovered at index:",first.prob.index," sample:",up$V1[first.prob.index]))
    r<-cor(diff(pt$V1),diff(up$V1[0-first.prob.index]))
    print(paste("correlation when removing first prob index from up file:",r))
    if(r>0.99)
    {
      print(paste("Removing",first.prob.index," from up"))
      up<-up[0-first.prob.index,]
    }
  }
} 


if(length(up)==length(pt$V1)){
  print(paste("lenght up:",length(up)))
  print(paste("length positrack:",length(pt$V1)))
  r<-cor(diff(up),diff(pt$V1))
  print(paste("correlation intervals up positrack:",r))
  if(r>0.99)
  {
    print(paste("saving",session,"up",sep="."))
    write.table(up,file=paste(session,"up",sep="."),quote = FALSE,row.names = FALSE, col.names = FALSE)
  }
}
  


