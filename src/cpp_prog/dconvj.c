#define _LARGEFILE_SOURCE
#define _FILE_OFFSET_BITS 64

#include<math.h>
#include<stdio.h>
#include<stdlib.h>
#include<string.h>
#define MBFL 2048



void cfilt(short prbuf[],short obuf[],float conv[],int ovl,int noconv,int prlen)
{
  int i,j;
  float sz;

  for(i=0;i<prlen;i++)
    {
      sz=0.;
      for(j=0;j<noconv;j++)
	sz+=prbuf[i+j]*conv[j];
      obuf[i]=(short)sz;
    }

}

int main(int argc, char *argv[])
{
  FILE *fpi,*fpo,*fpf;
  int chno,noin;
  float *conv,cin;
  int noconv;
  short **prbuf,**obuf,*tpbf;
  int bfl,i,j,ovl;
  if (!strcmp(argv[1],"-")) fpi=stdin;
    else fpi=fopen(argv[1],"rb");
  if (fpi==NULL)
    { fprintf(stderr,"Error opening file %s\n",argv[1]);exit(1);} 


  if (!strcmp(argv[3],"-")) fpo=stdout;
  else fpo=fopen(argv[3],"wb");
  if (fpo==NULL)
    { fprintf(stderr,"Error opening file %s\n",argv[3]);exit(1);}


  fpf=fopen(argv[2],"r");
  if (fpf==NULL)
    { fprintf(stderr,"Error opening file %s\n",argv[4]);exit(1);} 

  if (sscanf(argv[4],"%i",&chno)!=1)
    { fprintf(stderr,"Error reading parameter %s\n",argv[4]);exit(1);} 
  
  noconv=0;
  while(!feof(fpf))
    {
      if (fscanf(fpf,"%f",&cin)!=1) break;
      noconv++;
    }
  if ((conv=(float*)calloc(noconv,sizeof(float)))==NULL)
    { fprintf(stderr,"Memeory allocation error\n");exit(1);} 
  
  ovl=noconv/2+(noconv%2);

  rewind(fpf);
  for(i=0;i<noconv;i++)
    fscanf(fpf,"%f",&conv[i]);

  fclose(fpf);

  bfl=MBFL+2*ovl;
  
  if ((prbuf=(short**)calloc(chno,sizeof(short*)))==NULL)
    { fprintf(stderr,"Memeory allocation error\n");exit(1);} 

 /* in the end the buffer might be up to ovl longer if the last load is bigger than MBFL-ovl */
  for(i=0;i<chno;i++)
    if ((prbuf[i]=(short*)calloc(bfl+ovl,sizeof(short)))==NULL)
      { fprintf(stderr,"Memeory allocation error\n");exit(1);}

  if ((obuf=(short**)calloc(chno,sizeof(short*)))==NULL)
    { fprintf(stderr,"Memeory allocation error\n");exit(1);} 
  for(i=0;i<chno;i++)
    if ((obuf[i]=(short*)calloc(MBFL+ovl,sizeof(short)))==NULL)
      { fprintf(stderr,"Memeory allocation error\n");exit(1);}



  if ((tpbf=(short*)calloc(chno*bfl,sizeof(short)))==NULL)
    { fprintf(stderr,"Memeory allocation error\n");exit(1);} 

  if ((feof(fpi))||(fread(tpbf,sizeof(short),(bfl-ovl)*chno,fpi)!=(bfl-ovl)*chno))
   { fprintf(stderr,"Error: File must be minimum %i lenght \n",(bfl-ovl)*chno);exit(1);} 
 
  
  for(i=0;i<chno;i++)
    for(j=0;j<bfl-ovl;j++)
      prbuf[i][j+ovl]=tpbf[j*chno+i]; /*load first buffer */

  for(i=0;i<chno;i++) /*mirror the beginning but not the first data point */
    for(j=1;j<=ovl;j++)
      prbuf[i][ovl-j]=prbuf[i][j+ovl];


  while(1){
    for(i=0;i<chno;i++)
      cfilt(prbuf[i],obuf[i],conv,ovl,noconv,MBFL); 
    
    for(i=0;i<chno;i++)
      for(j=0;j<MBFL;j++)
	tpbf[j*chno+i]=obuf[i][j];

    if (fwrite(tpbf,sizeof(short),MBFL*chno,fpo)!=MBFL*chno)
      { fprintf(stderr,"Error writting output file\n");exit(1);} 


   /* move 2*ovl to the beginning - to create new overlap +include filtering the last overlap */
    
    for(i=0;i<chno;i++) 
      for(j=0;j<2*ovl;j++)
	prbuf[i][j]=prbuf[i][j+MBFL];

    
    noin=0;
    if ((feof(fpi))||(( noin=fread(tpbf,sizeof(short),MBFL*chno,fpi))!=MBFL*chno))
      break;
   
    /* load MBFL after the 2 overlap */
    for(i=0;i<chno;i++)
      for(j=0;j<MBFL;j++)
	prbuf[i][j+2*ovl]=tpbf[j*chno+i];
  }

/* end: there is ovl+noin/chno to filter */

  /* beside the unfiltered overlap add the loaded data to process */  
  
  
  for(i=0;i<chno;i++)
    for(j=0;j<noin/chno;j++)
      prbuf[i][j+2*ovl]=tpbf[j*chno+i];

  /*mirror in the ned ovl data */

  for(i=0;i<chno;i++) 
    for(j=1;j<=ovl;j++)
      prbuf[i][2*ovl+noin/chno+j-1]=prbuf[i][2*ovl+noin/chno-j-1];


  /* filter and write the remining data */
  for(i=0;i<chno;i++)
      cfilt(prbuf[i],obuf[i],conv,ovl,noconv,ovl+noin/chno); 
    
    for(i=0;i<chno;i++)
      for(j=0;j<ovl+noin/chno;j++)
	tpbf[j*chno+i]=obuf[i][j];

    if (fwrite(tpbf,sizeof(short),(ovl+noin/chno)*chno,fpo)!=(ovl+noin/chno)*chno)
      { fprintf(stderr,"Error writting output file\n");exit(1);} 


    fclose(fpo);
    fclose(fpi);
    return 0;
}
