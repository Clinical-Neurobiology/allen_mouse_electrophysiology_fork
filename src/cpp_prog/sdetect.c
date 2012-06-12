/* by Jozsef Csicsvari */
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
// compile: gcc -Wall -g -o sdetect sdetect.c -lm


#define MXSAMPL 1000000L /*maximum sample to examine */
#define BUFF 1024*16
#define MAX_CH 128
#define MAX_LEV 100
#define SCALE .9 /* from the mean to the max  where to set the initial threshold */

int main(int argc, char *argv[])
{
  FILE *fpc,*fpo,*fpd;
  char foname[100],fdname[100];
  long int nopr;
  int chno,chpr,chind[MAX_CH],i,j,smpr;
  short *bfin;
  int **bf;
  int delay,noin;
  int delpo,thresh,bitn;
  char fl;
  float stdthres,std;


  if (argc==1) fpc=stdin ; 
     else fpc=fopen(argv[1],"r");

  if (fpc==NULL)
    { printf("Error opening confih file\n");
      exit(1); }

  

  fscanf(fpc,"%s",fdname);
  if (!strcmp(fdname,"-")) fpd=stdin;
  else fpd=fopen(fdname,"rb");
	if (fpd==NULL)
	  {
	    fprintf(stderr,"Error opening data file %s",foname);
	    exit(1);
	  }


  fscanf(fpc,"%s",foname);
  if (!strcmp(foname,"-")) fpo=stdout;
  else fpo=fopen(foname,"w");
	if (fpo==NULL)
	  {
	    fprintf(stderr,"Error opening data file %s",foname);
	    exit(1);
	  }


  if  (fscanf(fpc,"%i",&chno)!=1)
    { printf("Error reading channel number\n");
      exit(1); }

  if  ((fscanf(fpc,"%i",&chpr)!=1)||(chpr>MAX_CH))
    { printf("Error reading processin channel number\n");
      exit(1); }


  for(i=0;i<chpr;i++)
    if  (fscanf(fpc,"%i",&chind[i])!=1)
      { printf("Error reading processing channel id \n");
	exit(1); }

  /* no of samples to skip after detection */
  if  (fscanf(fpc,"%i",&delay)!=1)
    { printf("Error reading processing spike lenght file\n");
      exit(1); }

 
  /* sampling rate in micro seconds */
  if  (fscanf(fpc,"%f",&stdthres)!=1)
    { printf("Error reading processing spike lenght file\n");
      exit(1); }

  /* sampling rate in micro seconds */
  if  (fscanf(fpc,"%f",&std)!=1)
    { printf("Error reading processing spike lenght file\n");
      exit(1); }


  if  (fscanf(fpc,"%i",&bitn)!=1)
    { printf("Error reading processing spike lenght file\n");
      exit(1); }
  if (bitn==12) bitn=2048; else bitn=0;

  bfin=(short*)malloc(sizeof(short)*BUFF*chno);
  if (bfin==NULL) { printf("memory allocation error\n"); exit(1);}

  bf=(int **)malloc(chpr*sizeof(int*));
  if (bf==NULL) { printf("memory allocation error\n"); exit(1);}

  for(i=0;i<chpr;i++)
    { 
      
      bf[i]=(int*)malloc(sizeof(int)*BUFF);
        if (bf[i]==NULL) { printf("memory allocation error\n"); exit(1);}
    }



nopr=0;
thresh=(int)(std*stdthres);
printf("Theshold=%i\n",thresh);
fl=0;
while((!feof(fpd))/*&&(nopr<MXSAMPL)*/)
  {

    noin=fread(bfin,sizeof(short),chno*BUFF,fpd);
    if (noin==0) break;
    

    smpr=noin/chno;
    for(i=0;i<chpr;i++)
    for(j=0;j<smpr;j++)
	  bf[i][j]=bitn-bfin[(j*chno+chind[i])];
  
    for(j=0;j<smpr;j++)
      {
	if (fl) {
	  delpo++;
	  if (delpo>=delay) fl=0;
	}
	for(i=0;i<chpr;i++)
	  {
	    
	    if ((!fl)&&(bf[i][j]>thresh))
	      {
 		fl=1;
		delpo=0;
		fprintf(fpo,"%li\n",nopr+(long)j);
	      } 
	  }
      }
    
    nopr+=(long)smpr;
  }



fclose(fpo);
fclose(fpd);
 return (0);
}
