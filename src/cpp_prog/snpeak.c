#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
//compile: gcc -Wall -g -o snpeak snpeak.c -lm
// by Jozsef Csicsvari

#define MXSAMPL 10000000L /*maximum sample to examine */
#define BUFF 1024*16
#define MAX_CH 128
#define MAX_LEV 100
#define SCALE .9 /* from the mean to the max  where to set the initial threshold */
#define mabs(x) (((x)>0)?(x):(-(x)))
int main(int argc, char *argv[])
{

  FILE *fpc,*fpi,*fpo,*fpd;
  char finame[100],foname[100],fdname[100];
  int chno,chpr,chind[MAX_CH],i,j,maxv,ptm,midx=0;
  long int dtpos,pkpos,pkpospr;
  int bflen,bfback,noin,reftm,maxpr=0;
  int *bf[MAX_CH],nbit;
  short *bft;

  pkpospr=0L;

  if (argc==1) fpc=stdin ; 
     else fpc=fopen(argv[1],"r");

  if (fpc==NULL)
    { printf("Error opening confih file\n");
      return(1); }


  fscanf(fpc,"%s",finame);
  if (!strcmp(finame,"-")) fpi=stdin;
  else  fpi=fopen(finame,"r");
  if (fpi==NULL)
    {
      fprintf(stderr,"Error opening data file %s",finame);
      return(1);
    }


  fscanf(fpc,"%s",fdname);
  if (!strcmp(fdname,"-")) fpd=stdin;
  else fpd=fopen(fdname,"rb");
	if (fpd==NULL)
	  {
	    fprintf(stderr,"Error opening data file %s",foname);
	    return(1);
	  }


  fscanf(fpc,"%s",foname);
  if (!strcmp(foname,"-")) fpo=stdout;
  else fpo=fopen(foname,"w");
	if (fpo==NULL)
	  {
	    fprintf(stderr,"Error opening data file %s",foname);
	    return(1);
	  }


  if  (fscanf(fpc,"%i",&chno)!=1)
    { printf("Error reading channel number\n");
      return(1); }

  if  ((fscanf(fpc,"%i",&chpr)!=1)||(chpr>MAX_CH))
    { printf("Error reading processin channel number\n");
      return(1); }


  for(i=0;i<chpr;i++)
    if  (fscanf(fpc,"%i",&chind[i])!=1)
      { printf("Error reading processing channel id \n");
	return(1); }

  if  ((fscanf(fpc,"%i",&bflen)!=1)||(bflen<1))
    { printf("Not right window number\n");
      return(1); }


  if  ((fscanf(fpc,"%i",&bfback)!=1)||(bfback<0))
    { printf("Error reading processin window number\n");
      return(1); }

  if  ((fscanf(fpc,"%i",&reftm)!=1)||(reftm<0))
    { printf("Error reading processin window number\n");
      return(1); }


  if  ((fscanf(fpc,"%i",&nbit)!=1)||(nbit<1))
    { printf("Error reading processin window number\n");
      return(1); }

 
  if (nbit==12) nbit=2048; else nbit=0;


  bflen+=2;
  bfback+=1; /* for checking peak */


  bft=(short*)malloc(bflen*2*chno);

  for(i=0;i<chpr;i++)
    bf[i]=(int*)malloc(bflen*sizeof(int));

  while(!feof(fpi))
    {
      if (fscanf(fpi,"%li",&dtpos)<1) break;
      fseek(fpd,(dtpos-bfback)*(long)chno*2L,SEEK_SET);
      noin=fread(bft,2,chno*bflen,fpd);
      if (noin<(bflen*chno)) break;
      for(i=0;i<chpr;i++)
	for(j=0;j<bflen;j++)
	  bf[i][j]=nbit-bft[(j*chno+chind[i])];
      

      maxv=bf[0][0];ptm=0;
      for(i=0;i<chpr;i++)
	for(j=1;j<bflen-1;j++)
	  {
	    if (bf[i][j]>maxv) {maxv=bf[i][j];ptm=j;midx=i;}
	  }


      if ((ptm==1)&&(bf[midx][0]>maxv)) continue; /* not a peak */
      if ((ptm==(bflen-2))&&(bf[midx][bflen-1]>maxv)) continue; /* not a peak */

      pkpos=dtpos-bfback+ptm;
     

      if (pkpos-pkpospr>reftm)
	{
	  if (pkpospr>0L)
	    fprintf(fpo,"%li\n",pkpospr);
	  pkpospr=pkpos;
	  maxpr=maxv;
	} else if (maxv>maxpr)
	  {
	    pkpospr=pkpos;
	    maxpr=maxv;
	  }

    }
  fprintf(fpo,"%li\n",pkpospr);  
  fclose(fpo);
  fclose(fpd);
  fclose(fpi);
  return 0;
}

