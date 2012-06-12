#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
// compile: gcc -Wall -g -o sm1m2 sm1m2.c -lm
// by Jozsef Csicsvari
#define PROCLEN 1000000L /*maximum sample to examine */
#define BUFF 1024*16
#define MAX_CH 128
#define MAX_LEV 100
#define SCALE .9 /* from the mean to the max  where to set the initial threshold */
#define mabs(x) (((x)>0)?(x):(-(x)))
int main(int argc, char *argv[])
{

  FILE *fpc,*fpi,*fpo,*fpd;
  char finame[100],foname[100],fdname[100];
  int chno,chpr,chind[MAX_CH],i;
  long int dtpos;
  int bfback,bflen,noin;
  long int pos;
  short *bft;
  int bf[MAX_CH],nbit;
  float mea[MAX_CH],mo2[MAX_CH],m1,m2;


  if (argc==1) fpc=stdin ; 
     else fpc=fopen(argv[1],"r");

  if (fpc==NULL)
    { printf("Error opening confih file\n");
      return(1); }


  fscanf(fpc,"%s",fdname);
  if (!strcmp(fdname,"-")) fpd=stdin;
  else fpd=fopen(fdname,"rb");
	if (fpd==NULL)
	  {
	    fprintf(stderr,"Error opening data file %s",foname);
	    return(1);
	  }




  fscanf(fpc,"%s",finame);
  if (!strcmp(finame,"-")) fpi=stdin;
  else  fpi=fopen(finame,"r");
  if (fpi==NULL)
    {
      fprintf(stderr,"Error opening data file %s",finame);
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


  if  (fscanf(fpc,"%i",&nbit)!=1)
    { printf("Error reading nbit\n");
      return(1); }

  if (nbit==12) nbit=2048; else nbit=0;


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



  bft=(short*)malloc(2*chno);

  fscanf(fpi,"%li",&dtpos);
  pos=0L;
  for(i=0;i<chpr;i++)
    mea[i]=mo2[i]=0.;

  while(!feof(fpd))
    {

      if ((dtpos+bflen-bfback)<pos)
	{
	  if (!feof(fpi))
	    if (fscanf(fpi,"%li",&dtpos)!=1) dtpos=0;
	}
      
      noin=fread(bft,2,chno,fpd);
      if (noin<(chno)) break;

      if ((pos>dtpos-bfback)&&(pos<dtpos-bfback+bflen)) { 
	pos+=1L;
	if (pos>PROCLEN) break;
	continue;
      }
      

      for(i=0;i<chpr;i++)
	  bf[i]=bft[chind[i]]-nbit;
      
      for(i=0;i<chpr;i++)
	{
	  mea[i]+=(float)bf[i];
	  mo2[i]+=(float)bf[i]*(float)bf[i];
	}

      pos+=1L;
      if (pos>PROCLEN) break;
    }
 for(i=0;i<chpr;i++)
   {
     if (pos==0L) m1=m2=0.;
     else {
       m1=mea[i]/(float)pos;
       m2=(mo2[i]-mea[i]*mea[i]/(float)pos)/((float)pos-1.);
       m2=sqrt(m2);
     }
    fprintf(fpo,"%f %f\n",m1,m2);
   }
fclose(fpo);
fclose(fpd);
fclose(fpi);
 return 0;
}


