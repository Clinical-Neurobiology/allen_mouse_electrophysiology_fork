#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
// compile: gcc -Wall -g -o sgetseg sgetseg.c -lm
// by Jozsef Csicsvari

/* sgetseg2.. debugged end of file spike deletion bug from sgetseg.c */
/* 2000 Apr 5 */

// read the res and fil and output to spk file
#define MXSAMPL 10000000L /*maximum sample to examine */
#define BUFF 1024*16
#define MAX_CH 128
#define MAX_LEV 100
#define SCALE .9 /* from the mean to the max  where to set the initial threshold */
#define mabs(x) (((x)>0)?(x):(-(x)))
int main(int argc, char *argv[])
{
  // parameter, res, fil, spk files
  FILE *file_pointer_configuration,*file_pointer_res,*file_pointer_spike,*file_pointer_filtered_data;
  char finame[100],foname[100],fdname[100];
  int chno,chpr,chind[MAX_CH],i,j,k;
  long int dtpos;
  int bflen,bfback,df1,df2,pk1,pk2,pk3,tm1,tm2,tm3,tm0,pk0;
  int p2p,maxp2p,chmp2p,tmmp2p1,tmmp2p2,tmmp2p3,noin,tmskip,minamp;
  long int pkpos,pkpospr;
  short *bft,*bfo;
  int *bf[MAX_CH];
  
  pkpos=pkpospr=0L;
  if (argc==1) file_pointer_configuration=stdin ; 
  else file_pointer_configuration=fopen(argv[1],"r");
  if (file_pointer_configuration==NULL)
    { printf("Error opening confih file\n");
      exit(1); }
  fscanf(file_pointer_configuration,"%s",finame);
  if (!strcmp(finame,"-")) file_pointer_res=stdin;
  else  file_pointer_res=fopen(finame,"r");  //res file
  if (file_pointer_res==NULL)
    {
      fprintf(stderr,"Error opening data file %s",finame);
      exit(1);
    }
  fscanf(file_pointer_configuration,"%s",fdname);
  if (!strcmp(fdname,"-")) file_pointer_filtered_data=stdin;
  else file_pointer_filtered_data=fopen(fdname,"rb"); // fil file
  if (file_pointer_filtered_data==NULL)
    {
      fprintf(stderr,"Error opening data file %s",foname);
      exit(1);
    }
  fscanf(file_pointer_configuration,"%s",foname);
  if (!strcmp(foname,"-")) file_pointer_spike=stdout;
  else file_pointer_spike=fopen(foname,"wb"); //  spike file
  if (file_pointer_spike==NULL)
    {
      fprintf(stderr,"Error opening data file %s",foname);
      exit(1);
    }
  if  (fscanf(file_pointer_configuration,"%i",&chno)!=1)
    { printf("Error reading total number of channels\n");
      exit(1); }
  
  if  ((fscanf(file_pointer_configuration,"%i",&chpr)!=1)||(chpr>MAX_CH))
    { printf("Error reading number of processing channels\n");
      exit(1); }
  for(i=0;i<chpr;i++)
    if  (fscanf(file_pointer_configuration,"%i",&chind[i])!=1)
      { printf("Error reading the list of processing channels\n");
	exit(1); }
  if  ((fscanf(file_pointer_configuration,"%i",&bflen)!=1)||(bflen<1))
    { printf("Not right window number\n");
      exit(1); }
  if  ((fscanf(file_pointer_configuration,"%i",&bfback)!=1)||(bfback<0))
    { printf("Error reading processin window number\n");
      exit(1); }
  bft=(short*)malloc(bflen*2*chno); // for all channels
  bfo=(short*)malloc(bflen*2*chpr); // for number of channels on the probe
  for(i=0;i<chpr;i++)
    bf[i]=(int*)malloc(bflen*sizeof(int)); // for each channel
  while(!feof(file_pointer_res))
    {
      if (fscanf(file_pointer_res,"%li",&dtpos)<1) break;
      fseek(file_pointer_filtered_data,(dtpos-bfback)*(long)chno*2L,SEEK_SET); // move to right time in file
      noin=fread(bft,2,chno*bflen,file_pointer_filtered_data); // read a window of data
      if (noin<(bflen*chno)) {
	/* bug fix here */
	for(i=0;i<chpr;i++) // for each channel, get the data into bf
	  for(j=0;j<bflen;j++)
	    bf[i][j]=bft[(j*chno+chind[i])];
	for(i=0;i<chpr;i++)
	  for(j=0;j<bflen;j++)
	    {
	      bfo[j*chpr+i]=bf[i][j]; // now transfer the bf to bfo
	    }
	fwrite(bfo,2,chpr*bflen,file_pointer_spike); // save to file_pointer_spike (spk)
	break;
      }
      for(i=0;i<chpr;i++)
	for(j=0;j<bflen;j++)
	  bf[i][j]=bft[(j*chno+chind[i])];
      for(i=0;i<chpr;i++)
	for(j=0;j<bflen;j++)
	  {
	    bfo[j*chpr+i]=bf[i][j];
	  }
      fwrite(bfo,2,chpr*bflen,file_pointer_spike);
    }
  fclose(file_pointer_spike);
  fclose(file_pointer_filtered_data);
  fclose(file_pointer_res);
  return 0;
}

