#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
// compile: gcc -Wall -g -o spower1 spower.c -lm
// obscure program. One should add comments when 
// there is no urgent paper to write


#define MAX_CHANNO 128
#define BL 2048

int main(argc, argv)
int argc;
char **argv;
{

  FILE *fpda,*fpout;
  int i,j,jj;
  int chno,bitn;
  int prno,chid[MAX_CHANNO];
  int zrl=2048; /* zero level for rc data -- 12 bit */
  int nread;
  short *inpbf,*val2;
  int *val[MAX_CHANNO],wind;
  double val1;

  if (!strcmp(argv[1],"-")) fpda=stdin;
  else  fpda=fopen(argv[1],"rb");
  if (fpda==NULL)
    {
      fprintf(stderr,"%s: Error opening data file %s\n",argv[0],argv[1]);
      return(1);
    }
  if (!strcmp(argv[2],"-")) fpout=stdout;
  else fpout=fopen(argv[2],"wb");
  if (fpout==NULL)
    {
      fprintf(stderr,"%s: Error opening data file %s\n",argv[0],argv[3]);
      return(1);
    }
  sscanf(argv[3],"%i",&chno);
  if ((chno<1)||(chno>MAX_CHANNO))
    {
      fprintf(stderr,"%s: Not proper channel number in command line\n",argv[0]);
      return(1);
    }
  sscanf(argv[4],"%i",&wind);
  if (wind<1)
    {
      fprintf(stderr,"%s: Not proper window\n",argv[0]);
      return(1);
    }
  sscanf(argv[5],"%i",&bitn);
  if (bitn<1)
    {
      fprintf(stderr,"%s: Not proper window",argv[0]);
      return(1);
    }
  sscanf(argv[6],"%i",&prno);
  if ((prno<1)||(prno>chno))
    {
      fprintf(stderr,"%s: Not proper channel processing number\n",argv[0]);
      return(1);
    }
  for(i=0;i<prno;i++)
    {
      sscanf(argv[7+i],"%i",&chid[i]); 
      if ((chid[i]<0)||(chid[i]>=chno))
	{
	  fprintf(stderr,"%s: Not proper chnnal code\n",argv[0]);
	  return(1);
	}
    }
  inpbf=(short*)calloc(BL*chno,sizeof(short));
  val2=(short*)calloc(BL*prno,sizeof(short));
  if ((inpbf==NULL)||(val2==NULL)) {
    printf("%s: Memory allocation error\n",argv[0]);
    return(1);
  }
  if (bitn==12) zrl=2048 ; else zrl=0;
  for(i=0;i<prno;i++)
    {
      val[i]=(int*)calloc(wind+BL-1,sizeof(int));

      if (val[i]==NULL)
	{
	  printf("%s: Memory allocation error\n",argv[0]);
	  return(1);
	}
    }
  for(i=0;i<prno;i++)
    for(j=0;j<BL+wind-1;j++)
      val[i][j]=0;

  while(!feof(fpda))
    {
      if ((nread=fread(inpbf,sizeof(short),BL*chno,fpda))==0) break;
	      
      nread=nread/chno;
      for(i=0;i<wind-1;i++)
	for(j=0;j<prno;j++)
	  val[j][i]=val[j][i+BL];

      for(j=0;j<prno;j++)
	for(i=0;i<nread;i++)
	  val[j][i+wind-1]=(int)(inpbf[i*chno+chid[j]])-zrl;

      for(j=0;j<prno;j++)
	for(i=0;i<nread;i++)
	  {
	    for(jj=0,val1=0.;jj<wind;jj++)
	      val1+=(double)val[j][i+jj]*(double)val[j][i+jj];
	    val2[i*prno+j]=(short)(zrl-(int)sqrt(val1));
	  }

      if (fwrite(val2,sizeof(short),nread*prno,fpout)<nread*prno)
	{
	  printf("%s: Error writting output\n",argv[0]);
	  return(1);
	}
      if (nread<BL) break;
    }
  fclose(fpout);
  fclose(fpda);
  return (0);
}


