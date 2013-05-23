#include<stdio.h>
#include<stdlib.h>
int main(int argc, char *argv[])
{
 
  FILE *fpr,*fpc,*fps,*fpf,*fpof,*fprw,*fpcw,*fpfw;
  FILE *fpsw,*fpnm;
  int ofs,nel,ofsp,ncl,clu,nft,fet,res;
  int spklen,nread,i;
  char *buff,nm[100],nmw[100];



  if (sscanf(argv[4],"%i",&nel)!=1)
    {fprintf(stderr,"Parameter error nel\n");return(1);}

  if (sscanf(argv[5],"%i",&spklen)!=1)
    {fprintf(stderr,"Parameter error nel\n");return(1);}

  
  buff=(char*)malloc(spklen);
  if (buff==NULL)
   {fprintf(stderr,"File allocation error spklen %i\n",spklen);return(1);}


  sprintf(nmw,"%s.res.%i",argv[1],nel);
  fpr=fopen(nmw,"r");
  if (fpr==NULL) 
    {fprintf(stderr,"Error opening file res\n");return(1);}

  sprintf(nmw,"%s.clu.%i",argv[1],nel);
  fpc=fopen(nmw,"r");
  if (fpc==NULL) 
    {fprintf(stderr,"Error opening file cluster\n");return(1);}
  if (fscanf(fpc,"%i",&ncl)!=1)
    {fprintf(stderr,"Error reading clu\n");return(1);}


  sprintf(nmw,"%s.fet.%i",argv[1],nel);
  fpf=fopen(nmw,"r");
  if (fpf==NULL) 
    {fprintf(stderr,"Error opening fet file\n");return(1);}
  if (fscanf(fpf,"%i",&nft)!=1)
    {fprintf(stderr,"Error reading fet\n");return(1);}

  sprintf(nmw,"%s.spk.%i",argv[1],nel);
  fps=fopen(nmw,"rb");
  if (fps==NULL) 
    {fprintf(stderr,"Error opening file spk\n");return(1);}



  fpnm=fopen(argv[2],"r");
  if (fpnm==NULL) 
    {fprintf(stderr,"Error opening file name \n");return(1);}


  fpof=fopen(argv[3],"r");
  if (fpof==NULL) 
    {fprintf(stderr,"Error opening file resofs\n");return(1);}

  ofsp=0;
  if (fscanf(fpof,"%i",&ofs)!=1)   
    {fprintf(stderr,"Error opening offset file\n");return(1);}
  


  if (fscanf(fpnm,"%s",nm)!=1) 
    {fprintf(stderr,"Error reading fname\n");return(1);}

  sprintf(nmw,"%s.res.%i",nm,nel);
  fprw=fopen(nmw,"w");

  sprintf(nmw,"%s.clu.%i",nm,nel);
  fpcw=fopen(nmw,"w");
  fprintf(fpcw,"%i\n",ncl);


  sprintf(nmw,"%s.fet.%i",nm,nel);
  fpfw=fopen(nmw,"w");
  fprintf(fpfw,"%i\n",nft);

  sprintf(nmw,"%s.spk.%i",nm,nel);
  fpsw=fopen(nmw,"wb");



  while(1)
    {
      if (fscanf(fpr,"%i",&res)!=1) break;
     


      if (res>=ofs)
	{
	  ofsp=ofs;
	  if (fscanf(fpof,"%i",&ofs)!=1) break;

	  if (fscanf(fpnm,"%s",nm)!=1) 
	    {fprintf(stderr,"Error reading fname\n");return(1);}

	  fclose(fprw);
	  sprintf(nmw,"%s.res.%i",nm,nel);
	  fprw=fopen(nmw,"w");

	  fclose(fpcw);
	  sprintf(nmw,"%s.clu.%i",nm,nel);
	  fpcw=fopen(nmw,"w");
	  fprintf(fpcw,"%i\n",ncl);

	  fclose(fpfw);
	  sprintf(nmw,"%s.fet.%i",nm,nel);
	  fpfw=fopen(nmw,"w");
	  fprintf(fpfw,"%i\n",nft);

	  fclose(fpsw);
	  sprintf(nmw,"%s.spk.%i",nm,nel);
	  fpsw=fopen(nmw,"wb");

	}
      fprintf(fprw,"%i\n",res-ofsp);

      if (fscanf(fpc,"%i",&clu)!=1) 
	{fprintf(stderr,"Error: Clu ended sooner than res\n");return(1);}
      
      fprintf(fpcw,"%i\n",clu);

      for(i=0;i<nft;i++)
	{
	  if (fscanf(fpf,"%i",&fet)!=1) 
	    {fprintf(stderr,"Error: Fet ended sooner than res\n");return(1);}
	  if (i<nft-1)
	    fprintf(fpfw,"%i ",fet);
	  else
	    fprintf(fpfw,"%i ",fet-ofsp);
	}
      fprintf(fpfw,"\n");
      nread=fread(buff,1,spklen,fps);
      if (nread!=spklen)
	{fprintf(stderr,"Error: spk ended sooner than res %i\n",nread);return(1);}
      fwrite(buff,1,spklen,fpsw);
    }
  

  return 0;
}
