/* sbasline papam_filename

by Jozsef Csicsvari

param_file:

inout_filename
bit [12 or 16]
chnanel number [1 2 4 8 16]
number of chnenels to process [ 1 ]
chnennel ids staring with 0 */
// compile with: gcc -Wall -g -o sbaslin1 sbaslin.c -lm
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#define MXSAMPL 500000L /*maximum sample to examine */
#define BUFF 1024*16
#define MAX_CH 128
#define MAX_LEV 100
#define SCALE .9 /* from the mean to the max  where to set the initial threshold */

int main(int argc, char *argv[])
{

  FILE *fpc,*fpd;
  char fdname[100];
  long int nopr;
  int chno,chpr,chind[MAX_CH],i,j,smpr;
  short  *bfin;
  int **bf;
  int noin;
  int bitn;
  double sz1,sz2,no,std;
  double val=pow(2.,2);
  if (argc==1) fpc=stdin ; 
  else fpc=fopen(argv[1],"r");
  
  if (fpc==NULL)
    { printf("Error opening confih file\n");
      return(1); }
  
  fscanf(fpc,"%s",fdname);
  val=strcmp(fdname,"-");
  if (!strcmp(fdname,"-")) fpd=stdin;
  else fpd=fopen(fdname,"rb");
  if (fpd==NULL)
    {
      fprintf(stderr,"Error opening data file %s",fdname);
      return(1);
    }
  
  if  (fscanf(fpc,"%i",&bitn)!=1)
    { printf("Error reading channel number\n");
      return(1); }
  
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
  
  bfin=(short*)malloc(sizeof(short)*BUFF*chno);
  if (bfin==NULL) { printf("memory allocation error\n"); return(1);}
  
  bf=(int **)malloc(chpr*sizeof(int*));
  if (bf==NULL) { printf("memory allocation error\n"); return(1);}
  
  for(i=0;i<chpr;i++)
    { 
      bf[i]=(int*)malloc(sizeof(int)*BUFF);
      if (bf[i]==NULL) { printf("memory allocation error\n"); return(1);}
    }

nopr=0;

sz1=sz2=no=0.;

if (bitn==12) bitn=2048; else bitn=0;

while((!feof(fpd))&&(nopr<MXSAMPL))
  {

    noin=fread(bfin,sizeof(short),chno*BUFF,fpd);
    if (noin==0) break;
    
    smpr=noin/chno;
    for(i=0;i<chpr;i++)
    for(j=0;j<smpr;j++)
	  bf[i][j]=bitn-bfin[(j*chno+chind[i])];
  
    for(j=0;j<smpr;j++)
      {
	for(i=0;i<chpr;i++)
	  {
	    
	    sz1=sz1+(double)bf[i][j];
	    sz2=sz2+((double)bf[i][j]*(double)bf[i][j]);
	    no=no+1.;
	  }
      }
    
    nopr+=(long)smpr;
  }

 std=sqrt((sz2-sz1*sz1/no)/(no-1.0));
 printf("%f\n",(float)std);
 fclose(fpd);
 return 0;
}

