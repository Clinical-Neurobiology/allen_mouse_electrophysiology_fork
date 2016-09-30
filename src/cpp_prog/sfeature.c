/* (slightly optimized sfeature.c...                       */
/* by Jozsef Csicsvari */
/* the optimization is achieved by tabulizing redundant    */
/* calculations and removing/reducing unneccesary coercions*/
/* haj 4/17/2000                                           */
/* (based on josef's code) */

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
// compile: gcc -Wall -g -o sfeature sfeature.c -lm


#define MAX_CHANNO 128
#define NRECSAMPLE 128 /* number of reconstructed samples */
#define EXTRA 4

#define mabs(x) (((x)>0)?(x):(-(x)))

#define MCS 5.
#define MCS1 3.

#define MAXFEAT 128
#define SIGN(a,b) ((b)<0 ? -fabs(a) : fabs(a))

#define NUMEIGENSPK 10000

int value(int num_sampl,int *sampl,double t);
int optimized_value0(int num_sampl,int *sampl,int h);
void one_iter(int x[], float **cor,float mea[],int ftno,int *num_obj);
void final(float **cor,float mea[],int ftno, int num_obj,float **prm, int prno);

int nbit;
int ftype;
int *eigpoi;
float ***cor,**mea,***prm;
float **cor1,*mea1,**prm1;
double * Sin_table, *Time_table, **Sz_table;
int  *iTime_table;


void find_one_peak(int chno,int *ptmout,int peakp,int peakgit,int *avb[],int *ptmval) {
  int pmax,ptm,i,j;
  pmax=avb[0][peakp];
  ptm=peakp;
  for(i=0;i<chno;i++) {
    for(j=peakp-peakgit;j<peakp+peakgit;j++)  {
      if (j<0) continue;
      if (avb[i][j]<pmax) {ptm=j;pmax=avb[i][j];}
    }
  }
  *ptmout=ptm;
  *ptmval=pmax;
  return;
}


void find_valleys(int chno,int inosm,int ptm,int tmbefsp,int tmaftsp,
	     int *val1,int *val2,int *tmv,int *avb[])
{
  int i,j,pm1,pm2,tma=0,tmb=0;
  pm1=pm2=avb[0][ptm];
  for(i=0;i<chno;i++) {
    for(j=ptm-tmbefsp;j<ptm;j++) {
      if (j<0) continue;
      if (avb[i][j]>pm1) { 
	pm1=avb[i][j]; 
	tma=j;
      }
    }
    for(j=ptm;j<(ptm+tmaftsp);j++) {
      if (j>=inosm) break;
      if (avb[i][j]>pm2) {
	pm2=avb[i][j];
	tmb=j;
      }
    }
  }
  *val1=pm1;
  *val2=pm2;
  *tmv=tmb-tma;
}


void find_power(int chno,int inosm,int ptm,int tmbefsp,int tmaftsp,
	     int *pow,int *avb[])
{
  int i,j;
  float sz,no,msz;

  msz=0.;
  for(i=0;i<chno;i++) {
    sz=no=0.;
    for(j=ptm-tmbefsp;j<ptm+tmaftsp;j++) {
      if (j<0) continue;
      if (j>=inosm) break;
      sz+=(avb[i][j]*avb[i][j]);
      no=no+1.;
    }
    sz=sqrt(sz/no);
    if (msz<sz) msz=sz;
  }
  *pow=(int)(msz*100.);
}

void find_peak_and_valleys(int chno,int inosm,int peakp,int peakgit,int tmbefsp,int tmaftsp,
		       int pt1[],int pt2[],int pt3[],int *avb[])
{
  int i,j,ptm,pmax,pm1,pm2,tm1,tm2;
  for(i=0;i<chno;i++)
    {
      pmax=avb[0][peakp];
      ptm=tm1=tm2=peakp;
      for(j=peakp-peakgit;j<peakp+peakgit;j++)
	{
	  if (j<0) continue;
	  if (avb[i][j]<pmax) {ptm=j;pmax=avb[i][j];}
	}
       
      for(j=ptm-tmbefsp,pm1=0;j<ptm;j++)
	{
	  if (j<0) continue;
	  if (mabs(avb[i][j]-pmax)>pm1)
	    {
	      pm1=mabs(avb[i][j]-pmax);
	      tm1=j;
	    }
	 
	}
      for(j=ptm,pm2=0;j<(ptm+tmaftsp);j++)
	{
	  if (j>=inosm) break;
	  if (mabs(avb[i][j]-pmax)>pm2)
	    {
	      pm2=mabs(avb[i][j]-pmax);
	      tm2=j;
	    }
	}

      	   pt1[i]=tm1;
	   pt2[i]=ptm;
	   pt3[i]=tm2;

     }

}


int load_restore_one_spike(FILE *fpda,int nosm,int mul,int chno,int *ave[],int *avb[],short *inpbf) {
  int i,j,k,h;
  double t;

  if (feof(fpda)) return -1;  
  if (fread(inpbf,sizeof(short),nosm*chno,fpda)==0) return -1;
  
  if (nbit) {
    for(i=0;i<nosm;i++) {
      for(j=0;j<chno;j++) {
	ave[j][i]=(int)inpbf[j+i*chno]-nbit;
      }
    }
  } 
  else {
    for(i=0;i<nosm;i++) {
      for(j=0;j<chno;j++) {
	ave[j][i]=(int)inpbf[j+i*chno];
      }
    }
  }
  if (nosm%2) {
    fprintf(stderr,"odd number sample! not optimized..\n");
    for(i=0;i<nosm;i++) {
      for(k=0;k<mul;k++) {
	t=i+(double)k/mul;
	for(j=0;j<chno;j++) {
	  avb[j][i*mul+k]=value(nosm,ave[j],t);
	}
      }
    }
  } 
  else {
    for(i=0,h=0;i<nosm;i++) {
      for(k=0;k<mul;k++,h++) {
	for(j=0;j<chno;j++) {
	  avb[j][i*mul+k]=optimized_value0(nosm,ave[j],h);
	}
      }
    }
  }
  return 0;
}


void load_std(int chno,float me[],float st[],FILE *fpstd)
{
  int i;
  for(i=0;i<chno;i++)
    {
      if (fscanf(fpstd,"%f %f",&me[i],&st[i])!=2)
	{
	  printf("Error reading std dev file\n");
	  return;
	}
      
    }
}

void create_single_eimatrix(int chno,int eism,int prno)
{
  int i,k;
  eigpoi=(int*)malloc(chno*eism*sizeof(int));
  cor1=(float**)malloc(chno*eism*sizeof(float*));
  mea1=(float*)malloc(chno*eism*sizeof(float));
  for(i=0;i<chno*eism;i++)
    {
      cor1[i]=(float*)malloc(chno*eism*sizeof(float));
    }
  
  prm1=(float**)malloc(prno*sizeof(float*));
  for(i=0;i<prno;i++)
    {
      prm1[i]=(float*)malloc(chno*eism*sizeof(float));
    }
  for(i=0;i<chno*eism;i++)
    {
      mea1[i]=0.;
      for(k=0;k<chno*eism;k++)
	cor1[i][k]=0.;
    }
  
}


void create_eimatrix(int chno,int eism,int prno)
{
  int i,j,k;
  eigpoi=(int*)malloc(eism*sizeof(int));
  if (eigpoi==NULL)
    {
      printf("Error allocating memory eigpoi\n");
      return;
    }
  cor=(float***)malloc(chno*sizeof(float**));
  mea=(float**)malloc(chno*sizeof(float*));
  for(i=0;i<chno;i++)
    {
      cor[i]=(float**)malloc(eism*sizeof(float*));
      mea[i]=(float*)malloc(eism*sizeof(float));
      for(j=0;j<eism;j++)
	cor[i][j]=(float*)malloc(eism*sizeof(float));
    }

  prm=(float***)malloc(chno*sizeof(float**));
  for(i=0;i<chno;i++)
    {
      prm[i]=(float**)malloc(prno*sizeof(float*));
      for(j=0;j<prno;j++)
	prm[i][j]=(float*)malloc(eism*sizeof(float));
    }

  for(i=0;i<chno;i++)
    for(j=0;j<eism;j++)
      {
	mea[i][j]=0.;
	for(k=0;k<eism;k++)
	  cor[i][j][k]=0.;
      }

}

void create_std(int chno,int ftno,int ftype,int prno,int eism,float me[],
	   float st[],float ***prm,float **prm1,FILE *fpsout) {
  float szf1=0,szf2=0;
  int i,j,k,ii;
  for(i=0;i<ftno;i++) {
    if ((ftype==1)||(ftype==2)) {
      j=i/5;
      szf1=me[j];szf2=st[j];
    }
    if (ftype==3)  {
      if (i<chno*prno)
	{
	  j=i/prno;
	  k=i%prno;
	  for(ii=0,szf1=szf2=0.;ii<eism;ii++) {
	    szf1+=prm[j][k][ii]*me[j];
	    szf2+=prm[j][k][ii]*st[j];
	  }
	}
      else {
	for(ii=0,szf1=szf2=0.;ii<chno;ii++) {
	  szf1+=me[ii]/chno;
	  szf2+=st[ii]/chno;
	}
      }
    }
    if (ftype==4)   {
      if (i<prno) {
	for(ii=0,szf1=szf2=0.;ii<eism*chno;ii++) {
	  j=ii/eism;
	  szf1+=prm1[i][ii]*me[j];
	  szf2+=prm1[i][ii]*st[j];
	}
      }
      else {
	for(ii=0,szf1=szf2=0.;ii<chno;ii++) {
	  szf1+=me[ii]/chno;
	  szf2+=st[ii]/chno;
	}
      }
    }
    fprintf(fpsout,"%f %f\n",szf1,szf2);
  }
}


/* constructs lookup table so that we don't recalculate sin, divisions, */
/* indicies, ... etc */
void construct_lookup_table(int nosm, int mul, double ** sin_table, double ** t_table, int ** it_table, double ***sztable) {
  int i,j,k,l;
  double t,di,ns;
  * sin_table= (double *) calloc(nosm*mul,sizeof(double));
  * t_table= (double *) calloc(nosm*mul,sizeof(double));
  * it_table= (int *) calloc(nosm*mul,sizeof(int));
  * sztable = (double **) calloc(nosm*mul,sizeof(double *));
  for (i=0;i<nosm*mul;i++) {
    if (!(*(* sztable + i) = (double *) calloc(nosm,sizeof(double)))) {
      fprintf(stderr,"Memory allocation error!! \n");
      return;
    };
  }
  
  ns = (double)nosm;

  for(i=0,j=0;i<nosm;i++) {
    for(k=0;k<mul;k++,j++) {
      t=i+(double)k/mul;
      *(*sin_table+j) = sin(t*M_PI);
      *(*t_table+j) = t;
      *(*it_table+j) = (int)t;
      for (l=0;l<nosm;) {
	di = t-l;
	/* even side */
	*(*(*sztable+j)+l) =  1.0/(di+ns) + 1.0/di + 1.0/(di-ns);
	/* odd side */
	di = ++l-t;
	*(*(*sztable+j)+l++) =  1.0/(di+ns) + 1.0/di + 1.0/(di-ns);
      }
    }
  }
}

/* destructs lookup table ... doesn't really need it, but it's just neat */
/* to have it */

void destruct_lookup_table(int nosm, int mul, double ** sin_table, double ** t_table, int ** it_table, double ***sztable) {
  int i;
  free(* sin_table);
  free(* t_table);
  free(* it_table);
  for (i=0;i<nosm*mul;i++) {
    free(*(* sztable + i));
  };
  free(* sztable);
}

int main(int argc, char ** argv) {
  float me[MAX_CHANNO],st[MAX_CHANNO];
  FILE *fpda,*fpout,*fpc,*fpsout,*fpstd;
  int i,j,k,ftno;
  int chno,nosm,inosm;
  char inps[100];
  short *inpbf;
  int *ave[MAX_CHANNO],*avb[MAX_CHANNO],mul;
  int peakp,peakgit,ptm;
  int tmbefsp,tmaftsp,p1,p2,p3;
  int pt1[MAX_CHANNO],pt2[MAX_CHANNO],pt3[MAX_CHANNO],ptp1[MAX_CHANNO],ptp2[MAX_CHANNO];
  int prno,eisk=0,eis_kk;
  int num_obj=0,eism;
  int ptv,val1,val2,pow1,tmv;
  float szei;

  printf("(a little bit) optimized sfeature 1.3\n");

  fpc=fopen(argv[1],"r"); // junk
  if (fpc==NULL)    {
    printf("error opening config file\n");
    return(1);
  }

  fscanf(fpc,"%s",inps); // spk.t
  fpda=fopen(inps,"rb");  // da for waveform
  if (fpda==NULL)  {
    fprintf(stderr,"Error opening data file %s",inps);
    return(1);
  }


  fscanf(fpc,"%s",inps); // m1m2.T
  fpstd=fopen(inps,"r"); // fp std
  if (fpstd==NULL) {
    fprintf(stderr,"Error opening data file %s",inps);
    return(1);
  }

  fscanf(fpc,"%s",inps); // fet.T
  fpout=fopen(inps,"w"); // to write
  if (fpout==NULL)   {
    fprintf(stderr,"Error opening data file %s",inps);
    return(1);
  }

  fscanf(fpc,"%s",inps); // mm.T
  fpsout=fopen(inps,"w"); // fpsout 
  if (fpsout==NULL) {
    fprintf(stderr,"Error opening data file %s",inps);
    return(1);
  }

  if (fscanf(fpc,"%i",&nbit)!=1) {
    printf("Parameter error\n");
    return(1);
  }

  if (nbit==12) nbit=2048; else nbit=0;

  fscanf(fpc,"%i",&chno);
  if ((chno<1)||(chno>MAX_CHANNO)) {
    fprintf(stderr,"Not proper channel number in chno ");
    return(1);
  }


  fscanf(fpc,"%i",&nosm);
  if (nosm<1) {
    fprintf(stderr,"Not proper sample number in  nosm");
    return(1);
  }


  fscanf(fpc,"%i",&peakp);
  if (peakp<0) {
    fprintf(stderr,"Not proper sample number in  peakp");
    return(1);
  }

  mul=NRECSAMPLE/nosm;

  peakgit=1; /*from peakp how many samples aound it look for the real peak */


  fscanf(fpc,"%i",&tmbefsp);
  if (tmbefsp<1) {
    fprintf(stderr,"Not proper sample number in tmbefsp ");
    return(1);
  }

  fscanf(fpc,"%i",&tmaftsp);
  if (tmaftsp<1) {
    fprintf(stderr,"Not proper sample number in  tmaftsp");
    return(1);
  }


  fscanf(fpc,"%s",inps);
  if (!strcmp(inps,"a"))
    { ftno=chno*2;ftype=1; }else
      if (!strcmp(inps,"b")) { ftype=2; ftno=chno*5;}
      else if (!strcmp(inps,"eigen"))  {
	ftype=3;
      }else 
	if (!strcmp(inps,"eigen_merge"))  {
	  ftype=4;
	}else{
	  printf("Option double_check // no_double_check // eigen is missing\n");
	  return(1);
	} 

  if ((ftype==3)||(ftype==4))
    {
      fscanf(fpc,"%i",&prno);
      if (prno<1)
	{
	  fprintf(stderr,"Not proper sample config file\n");
	  return(1);
	}
      if (ftype==3) ftno=chno*prno+EXTRA; else ftno=prno+EXTRA;

      fscanf(fpc,"%i",&eism);
      if (eism<1)
	{
	  fprintf(stderr,"Not proper config file\n");
	  return(1);
	}

      eisk=(tmbefsp+tmbefsp)*mul/eism;

    }



  load_std(chno,me,st,fpstd);

  inpbf=(short*)calloc(nosm*chno,sizeof(short));

  for(j=0;j<chno;j++)
    {
      ave[j]=(int*)malloc(nosm*sizeof(int*));
      avb[j]=(int*)malloc(nosm*sizeof(int*)*mul);
    }


  inosm=nosm*mul;
  peakp=peakp*mul;
  peakgit=peakgit*mul;
  tmbefsp=tmbefsp*mul;
  tmaftsp=tmaftsp*mul;
  eis_kk = eism/2*eisk;

  fprintf(fpout,"%i\n",ftno);

  /******************************************************/
  /************ real calculation starts here ************/
  /******************************************************/

  construct_lookup_table(nosm,mul,&Sin_table,&Time_table,&iTime_table, &Sz_table);

  if (ftype==3) {
    create_eimatrix(chno,eism,prno);
  } else if (ftype==4)  {
    create_single_eimatrix(chno,eism,prno);
  }
  
  /* this is the routine to calculate eigen vectors/values */

  if ((ftype==3)||(ftype==4)) {
    while(!feof(fpda)) {
      if (load_restore_one_spike(fpda,nosm,mul,chno,ave,avb,inpbf)==-1) break;
      find_one_peak(chno,&ptm,peakp,peakgit,avb,&ptv);
      if (ftype==3) {
	for(i=0;i<chno;i++) {
	  if ((ptm-eis_kk<0)||(ptm+eis_kk>inosm)) {
	    printf("Error Eigen samples are out of range1 %i %i \n",ptm,eis_kk);
	    return(1);
	  }
	  for(j=0;j<eism;j++) {
	    eigpoi[j]=avb[i][ptm-eis_kk+j*eisk];
	  }
	  one_iter(eigpoi,cor[i],mea[i],eism,&num_obj);
	}
      }
      else {
	for(i=0;i<chno;i++) {
	  if ((ptm-eis_kk<0)||(ptm+eis_kk>inosm)) {
	    printf("Error Eigen samples are out of range2\n");
	    return(1);
	  }
	  for(j=0;j<eism;j++) {
	    eigpoi[j+eism*i]=avb[i][ptm-eis_kk+j*eisk];
	  }
	}
	one_iter(eigpoi,cor1,mea1,eism*chno,&num_obj);
      }
      if (num_obj>NUMEIGENSPK) break;
    }
    if (ftype==3)
      for(i=0;i<chno;i++)
	final(cor[i],mea[i],eism,num_obj,prm[i], prno);
    else  final(cor1,mea1,eism*chno,num_obj,prm1, prno);
    rewind(fpda);
  }

  /* this is the routine to project spike vectors by eigen vectors */
  /* (if the file type is 3 or 4 */

  while(!feof(fpda)) 
    {
      if (load_restore_one_spike(fpda,nosm,mul,chno,ave,avb,inpbf)==-1) break;
      if (ftype<3) 
	{
	  find_peak_and_valleys(chno,inosm,peakp,peakgit,tmbefsp,tmaftsp,pt1,pt2,pt3,avb);
	  if (ftype==1) 
	    {
	      for(i=0;i<chno;i++) 
		{
		  ptp1[i]=avb[i][pt2[i]]-avb[i][pt1[i]];
		  ptp2[i]=avb[i][pt2[i]]-avb[i][pt3[i]];
		}
	      for(i=0;i<chno;i++) 
		{
		  fprintf(fpout,"%i %i ",ptp1[i],ptp2[i]);
		}
	    } 
	  else if (ftype==2) 
	    {
	      for(i=0;i<chno;i++) {
		ptp1[i]=avb[i][pt2[ptm]]-avb[i][pt1[ptm]];
		ptp2[i]=avb[i][pt2[ptm]]-avb[i][pt3[ptm]];
	      }
	      for(i=0;i<chno;i++) {
		fprintf(fpout,"%i %i ",ptp1[i],ptp2[i]);
		p1=avb[i][pt2[ptm]];p2=avb[i][pt1[ptm]];p3=avb[i][pt3[ptm]];
		fprintf(fpout,"%i %i %i ",p1,p2,p3);
	      }
	    }
	}
      
      else if ((ftype==3)||(ftype==4)) 
	{
	  find_one_peak(chno,&ptm,peakp,peakgit,avb,&ptv); 
	  find_valleys(chno,inosm,ptm,tmbefsp,tmaftsp,&val1,&val2,&tmv,avb);
	  find_power(chno,inosm,ptm,tmbefsp,tmaftsp,&pow1,avb);
	  if (ftype==3) 
	    {
	      for(i=0;i<chno;i++) 
		{
		  if ((ptm-eis_kk<0)||(ptm+eis_kk>inosm)) {
		    printf("Error Eigen samples are out of range %d %d\n",ptm,eis_kk);
		    return(1);
		  }
		  for(j=0;j<eism;j++) 
		    { 
		      eigpoi[j]=avb[i][ptm-eis_kk+j*eisk];
		    }
		  for(j=0;j<prno;j++) 
		    {
		      for(k=0,szei=0.;k<eism;k++) 
			{
			  szei+=(float)eigpoi[k]*prm[i][j][k];
			}
		      fprintf(fpout,"%i ",(int)szei);
		    }
		}
	    }
	  else if (ftype==4) 
	    {
	      for(i=0;i<chno;i++) 
		{
		  if ((ptm-eis_kk<0)||(ptm+eis_kk>inosm)) 
		    {
		      printf("Error Eigen samples are out of range\n");
		      return(1);
		    }
		  for(j=0;j<eism;j++)
		    eigpoi[j+i*eism]=avb[i][ptm-eis_kk+j*eisk];
		}
	      for(j=0;j<prno;j++) 
		{
		  int kk = eism*chno;
		  for(k=0,szei=0.;k<kk;k++)
		    szei+=(float)eigpoi[k]*prm1[j][k];
		  fprintf(fpout,"%i ",(int)szei);
		}
	    }
	  fprintf(fpout,"%i %i %i %i ",val1-ptv,val2-ptv,pow1,tmv);
	}
      fprintf(fpout,"\n");
    }
  create_std(chno,ftno,ftype,prno,eism,me,st,prm,prm1,fpsout);
  destruct_lookup_table(nosm,mul,&Sin_table,&Time_table,&iTime_table, &Sz_table);
  fclose(fpout);
  fclose(fpda);
  fclose(fpsout);
  fclose(fpstd);
  return 0;
}

/******************************/
/* reconsruct value of signal */
/******************************/

int optimized_value0(int num_sampl,int *sampl,int h)
{
  /* assumes even num_sampl */
  int i,it;
  double sz1,sina,t;
  
  t = Time_table[h];
  it = iTime_table[h];

  if (t-it==0.0) {
    return sampl[it];
  }
    
  sina=Sin_table[h];

  for(i=0,sz1=0.0;i<num_sampl;i++) {
    sz1+=sampl[i]*Sz_table[h][i];
  }
  return (int)(sina*sz1/M_PI);
}

int optimized_value0_old(int num_sampl,int *sampl,int h)
{
  /* assumes even num_sampl */
  int i,it;
  double sz,sz1,di,ns,sina,t;
  ns = num_sampl; /* make it double! */
  
  t = Time_table[h];
  it = iTime_table[h];

  if (t-it==0.0) {
    return sampl[it];
  }
    
  sina=Sin_table[h];

  for(i=0,sz1=0.0;i<num_sampl;) {
    di = t-i;
    /* even side */
    /* j = -1 */   /* j = 0 */   /* j = 1 */
    sz = 1.0/(di+ns) + 1.0/di + 1.0/(di-ns);
    sz1+=sampl[i]*sz;

     /* odd side */
 
    di = ++i-t;
    /* j = -1 */   /* j = 0 */   /* j = 1 */
    sz = 1.0/(di-ns)+ 1.0/di + 1.0/(di+ns);
    sz1+=sampl[i++]*sz;
  }
  return (int)(sina*sz1/M_PI);
}



int value(int num_sampl,int *sampl,double t)
{
  int i,j,ugro;
  double sz,sz1,sina,sinb,sinc;
  
  if ((t>=0)&&(t<num_sampl)&&(t-(int)(t)==0))
    {
      return sampl[(int)(t)];
    }
  sina=sin(M_PI*t);
  sinb = -sina;  /* sinb=sin(M_PI*(t+1)); */
  
  for(i=0,sz1=0.0;i<num_sampl;i++) {
    for(j=-1,sz=0.0;j<2;j++) {
      ugro=j*num_sampl;
      if ((mabs(ugro-i)%2)==0) sinc=sina; else sinc=sinb;
      sz+=sinc/((t-(double)(i+ugro)) );
    }
    sz1+=sampl[i]*sz;
  }
  return (int)(sz1/M_PI);
}



void tred(float **a,int n,float d[],float e[]) {
  int l,k,j,i;
  float scale,hh,h,g,f;

  for (i=n;i>=2;i--) {
    l=i-1;
    h=scale=0.0;
    if (l>1) {
      for (k=1;k<=l;k++)
	scale += fabs(a[i][k]);
      if (scale == 0.0)
	e[i]=a[i][l];
      else {
	for (k=1;k<=l;k++) {
	  a[i][k] /=scale;
	  h+=a[i][k]*a[i][k];
	}
	f=a[i][l];
	g = f>0 ? -sqrt(h) : sqrt(h);
	e[i]=scale*g;
	h -= f*g;
	a[i][l]=f-g;
	f=0.0;
	for(j=1;j<=l;j++) {
	  a[j][i]=a[i][j]/h;
	  g=0.0;
	  for (k=1;k<=j;k++)
	    g+= a[j][k]*a[i][k];
	  for (k=j+1;k<=l;k++)
	    g+=a[k][j]*a[i][k];
	  e[j]=g/h;
	  f +=e[j]*a[i][j];
	}
	hh=f/(h+h);
	for (j=1;j<=l;j++) {
	  f=a[i][j];
	  e[j]=g=e[j]-hh*f;
	  for(k=1;k<=j;k++)
	    a[j][k] -= (f*e[k]+g*a[i][k]);
	}		     
      }
    } else 
      e[i]=a[i][l];
    d[i]=h;
  }

  d[1]=0.0;
  e[1]=0.0;
  for(i=1;i<=n;i++) {
    l=i-1;
    if (d[i]) {
      for (j=1;j<=l;j++) {
	g=0.0;
	for (k=1;k<=l;k++)
	  g+= a[i][k]*a[k][j];
	for(k=1;k<=l;k++)
	  a[k][j] -= g*a[k][i];
      }
    }
    d[i]=a[i][i];
    a[i][i]=1.0;
    for(j=1;j<=l;j++) a[j][i]=a[i][j]=0.0;
  }
}


void tqli(float d[],float e[],int n,float **z) {
  int m,l,iter,i,k;
  float s,r,p,g,f,dd,c,b;
  void nrerror();

  for (i=2;i<=n;i++) e[i-1]=e[i];
  e[n]=0.0;
  for(l=1;l<=n;l++) {
    iter=0;
    do {
      for(m=l;m<=n-1;m++) {
	dd=fabs(d[m])+fabs(d[m+1]);
	if (fabs(e[m])+dd == dd) break;
      }
      if (m != l) {
	if (iter++ == 1000){ printf("too many iteration in TQLI");
	  return; }
	g=(d[l+1]-d[l])/(2.0*e[l]);
	r=sqrt((g*g)+1.0);
	g=d[m]-d[l]+e[l]/(g+SIGN(r,g));
	s=c=1.0;
	p=0.0;
	for (i=m-1;i>=l;i--) {
	  f=s*e[i];
	  b=c*e[i];
	  if (fabs(f) >= fabs(g)) {
	    c=g/f;
	    r=sqrt((c*c)+1.0);
	    e[i+1]=f*r;
	    c *= (s=1.0/r);
	  }
	  else {
	    s=f/g;
	    r=sqrt((s*s)+1.0);
	    e[i+1]=g*r;
	    s *= (c=1.0/r);
	  }
	  g=d[i+1]-p;
	  r=(d[i]-g)*s+2.0*c*b;
	  p=s*r;
	  d[i+1]=g+p;
	  g=c*r-b;
	  for(k=1;k<=n;k++) {
	    f=z[k][i+1];
	    z[k][i+1]=s*z[k][i]+c*f;
	    z[k][i]=c*z[k][i]-s*f;
	  }
	}  
	d[l]=d[l]-p;
	e[l]=g;
	e[m]=0.0;
      }
    } while( m!=l);
  }
}	

void eigenc(float **m,float ev[], int ftno) {
  float **z;
  float *d,*e;
  int i,j;

  z=(float**)malloc((ftno+1)*sizeof(float*));
  d=(float*)malloc((ftno+1)*sizeof(float));
  e=(float*)malloc((ftno+1)*sizeof(float));

  for(i=1;i<=ftno;i++)    {
    z[i]=(float*)malloc((ftno+1)*sizeof(float));
  }

  for(i=0;i<ftno;i++)
    for(j=0;j<ftno;j++)
      z[i+1][j+1]=m[i][j];

  tred(z,ftno,d,e);
  tqli(d,e,ftno,z);
  for(i=0;i<ftno;i++) {
    ev[i]=d[i+1];
    for(j=0;j<ftno;j++)
      m[i][j]=z[i+1][j+1];
  }


  for(i=1;i<=ftno;i++) {
    free(z[i]);
  }
  free(z);
  free(d);
  free(e);

}     


void one_iter(int x[], float **cor,float mea[],int ftno,int *num_obj) {
  int i,j;
  for ( j=0;j<ftno;j++)
    mea[j]+=x[j];
  for ( i=0;i<ftno;i++)
    for ( j=i;j<ftno;j++)
      cor[i][j]+=x[i]*x[j];  
  (*num_obj)++;
}


void final(float **cor,float mea[],int ftno, int num_obj,float **prm, int prno)  {
  int i,j,sei;
  float seg;
  float *ev,sz1,sz2;
  int *ind;

  ev=(float*)malloc(ftno*sizeof(float));
  ind=(int*)malloc(ftno*sizeof(int));

  for (i=0;i<ftno;i++) mea[i]=mea[i]/(float)num_obj;

  for (i=0;i<ftno;i++)
    for ( j=i;j<ftno;j++)  
      cor[j][i]=cor[i][j]=cor[i][j]/(float)num_obj-mea[i]*mea[j]; 
	
  

  printf("Solving Eigen equation...");
  eigenc(cor,ev,ftno);
  printf("finished!\n");

  sz1=0.;
  for(i=0;i<ftno;i++) { ind[i]=i;sz1+=ev[i];}

  for(i=0;i<ftno-1;i++)
    for(j=0;j<ftno-1-i;j++)
      if (ev[j]<ev[j+1]) {
	seg=ev[j];
	ev[j]=ev[j+1];
	ev[j+1]=seg;
	sei=ind[j];
	ind[j]=ind[j+1];
	ind[j+1]=sei;
      }

  for(j=0;j<prno;j++)
    for(i=0;i<ftno;i++)         {
      prm[j][i]=cor[i][ind[j]];
    }
  sz2=0.;
  printf("Variances per feature:  ");
  for(j=0;j<prno;j++) {printf("%5.4f ",ev[j]/sz1);sz2+=ev[j];}

  printf("\nOverall projected variances : %f5.4\n",sz2/sz1);
      
  free(ev);
  free(ind);

}


