#include<stdio.h>
#define MAX_FL 256
#define MAX_CL 256
// compile: gcc -Wall -g -o spnmergeclu spnmergeclu.c
// code writen by Jozsef Csicsvari
int main(int argc, char *argv[])
{
  
  FILE *fptm[MAX_FL],*fpcl[MAX_FL],*fpoc,*fpot;
  FILE *fpc;
  char inps[100];
  long tm[MAX_FL],mint=0;
  int fl[MAX_FL];
  int clu[MAX_FL];
  int clno[MAX_CL];
  int clid[MAX_FL][MAX_CL],po;
  int flend,minid=0;
  char fifl;


  int i,j;
  int nfl;
  
  fpc=fopen(argv[1],"r");
  if (fpc==NULL)
  {
    printf("error opening %s\n",argv[1]);
    return(1);
  }

  fscanf(fpc,"%s",inps);
  fpoc=fopen(inps,"w");
  if (fpoc==NULL)
  {
    fprintf(stderr,"Error opening data file %s\n",inps);
    return(1);
  }

  fscanf(fpc,"%s",inps);
  fpot=fopen(inps,"w");
  if (fpot==NULL)
  {
    fprintf(stderr,"Error opening data file %s\n",inps);
    return(1);
  }
  
  if (fscanf(fpc,"%i",&nfl)!=1);
  if ((nfl<1)||(nfl>MAX_FL))
    {
      fprintf(stderr,"Not proper file number ");
      return(1);
    }

  // loop for tetrode files, clu and res
  for(i=0;i<nfl;i++)
   {
     fscanf(fpc,"%s",inps);
     fpcl[i]=fopen(inps,"r");
     if (fpcl[i]==NULL)
       {
	 fprintf(stderr,"Error opening data file %s\n",inps);
	 return(1);
       }
     fscanf(fpc,"%s",inps);
     fptm[i]=fopen(inps,"r");
     if (fptm[i]==NULL)
       {
	 fprintf(stderr,"Error opening data file %s",inps);
	 return(1);
       }
   }
  
  for(i=0;i<nfl;i++)
    {
      if (fscanf(fpcl[i],"%i",&clno[i])!=1)
	{
	  printf("Cannot read %i-th cluster file\n",i);
	  return(1);
	}
    }
  
 
  po=2;
  for(i=0;i<nfl;i++)
    {
      for(j=0;j<=clno[i];j++)
	{
	  if (j<2) clid[i][j]=j;
	  else clid[i][j]=po++;
	}
    }
  po--;
  fprintf(fpoc,"%i\n",po);


  flend=0;
  for(i=0;i<nfl;i++)
    {
      fl[i]=1;
      if ((fscanf(fptm[i],"%li",&tm[i])!=1)||(fscanf(fpcl[i],"%i",&clu[i])!=1))
	{
	  fl[i]=0;
	  flend++;
	}
    }

  
  while(flend<nfl)
    {
      fifl=1;
      for(i=0;i<nfl;i++)
	{
	  if (!fl[i]) continue;
	  if ((fifl)||(mint>tm[i])) { mint=tm[i];minid=i;fifl=0;}
	}
      fprintf(fpoc,"%i\n",clid[minid][clu[minid]]);
      fprintf(fpot,"%li\n",mint);

      if (fscanf(fptm[minid],"%li",&tm[minid])!=1)
	{
	 fl[minid]=0;
	 flend++;
	}else fscanf(fpcl[minid],"%i",&clu[minid]);
      
    }
  return 0;
}
