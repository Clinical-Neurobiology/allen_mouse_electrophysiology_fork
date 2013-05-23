#include<stdio.h>
#include<stdlib.h>

int main(int argc, char *argv[])
{
  FILE *fpicl,*fpit,*fpocl,*fpot,*fpift,*fpisp,*fpoft,*fposp;
  int cl,tm;
  short *bf;
  int i,chno,bflen,ft[1000],ftno;

  fpicl=fopen(argv[1],"r");
  if (fpicl==NULL)
    {
      printf("Error opening file %s",argv[1]);
      return(1);
    }

  fpit=fopen(argv[2],"r");
  if (fpit==NULL)
    {
      printf("Error opening file %s",argv[2]);
      return(1);
    }

  fpift=fopen(argv[3],"r");
  if (fpift==NULL)
    {
      printf("Error opening file %s",argv[3]);
      return(1);
    }


  fpisp=fopen(argv[4],"rb");
  if (fpisp==NULL)
    {
      printf("Error opening file %s",argv[4]);
      return(1);
    }


  fpocl=fopen(argv[5],"w");
  if (fpocl==NULL)
    {
      printf("Error opening file %s",argv[5]);
      return(1);
    }

  fpot=fopen(argv[6],"w");
  if (fpot==NULL)
    {
      printf("Error opening file %s",argv[6]);
      return(1);
    }

  fpoft=fopen(argv[7],"w");
  if (fpoft==NULL)
    {
      printf("Error opening file %s",argv[7]);
      return(1);
    }


  fposp=fopen(argv[8],"wb");
  if (fposp==NULL)
    {
      printf("Error opening file %s",argv[8]);
      return(1);
    }


  if (sscanf(argv[9],"%i",&chno)!=1) // number of channels for that probe
  {
   printf("Error of cluster number %s",argv[9]);
      return(1);
  }

if (sscanf(argv[10],"%i",&bflen)!=1)
  {
    printf("Error of cluster number %s",argv[10]); // buffer length
      return(1);
  }

 

 fscanf(fpicl,"%i",&cl); // first line of clu file
 fprintf(fpocl,"%i\n",cl);
 
 fscanf(fpift,"%i",&ftno); // first line of fet file
 fprintf(fpoft,"%i\n",ftno);

 bf=(short*)malloc(bflen*2*chno);
 
 while(!feof(fpit))
   {
     
     if (fscanf(fpicl,"%i",&cl)!=1) break;
     
     if (fscanf(fpit,"%i",&tm)!=1) {
       printf("The time file is shorter than the cluster file %i %i \n",cl,tm);
       break;
     }
     
     for(i=0;i<ftno;i++)
       if (fscanf(fpift,"%i",&ft[i])!=1) {
	 printf("The feature file is shorter than the cluster file %i %i \n",cl,tm);
	 break;
       }
     
     
     
     fread(bf,2,chno*bflen,fpisp);
    

    if  (cl>0) 
      {
	fprintf(fpocl,"%i\n",cl);
	fprintf(fpot,"%i\n",tm);
	for(i=0;i<ftno;i++) fprintf(fpoft,"%i ",ft[i]);
	fprintf(fpoft,"\n"); // changed from fprintf(fpoft,"\n",ft[i]);
	fwrite(bf,2,chno*bflen,fposp);
      }
    
  }


fclose(fpicl);
fclose(fpit);
fclose(fpift);
fclose(fpisp);
fclose(fpocl);
fclose(fpot);
fclose(fpoft);
fclose(fposp);
 return 0;
}
