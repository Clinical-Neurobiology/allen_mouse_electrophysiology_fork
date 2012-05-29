#include <string>
#include <iostream>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "libelectro.h"
#define TINY 1.0e-20;
using namespace std;
void klustasist(int ftno, // number of features
	     int clno, // number of cluster+1
	     int nodt, // res lines (or clu_lines -1)
	     int* clustpr, // clu
	     int** ftr,
	     int* clu1,
	     int* clu2,
	     double* error,
	     int num_pairs); // number of spikes
double numClusters();
void calcMeans(int clu,
	       int nDims,
	       int nodt,
	       int* clustpr,
	       int** ftr,
	       double* Mean,  
	       int& LengthClu); // assigned in function 
  
double calcMeanOfColumnCluster(int ClusNo,int ColumNo);
void fillCovariance(int clu,int nDims, int nodt,int* clustpr, double* Mean, double** Cov,int** ftr, int LengthClu);
void fillDx(int nDims, 
	    int nodt, 
	    double* Mean,
	    double** Dx, 
	    int**ftr);
void fillY(int nDims, int nodt, double** Dx,double** Y, double** InvCov);
double findMax(int *ith ,int *jth, int clno, double** ErrorMat, double** CopyErrorMat);
double calcMeanColP(int Col,int ClustNo,int nodt,int* clustpr, double** JointProb);
void fillJointProb(int nodt,int clno, double** JointProb);
void lubksb(double **a,int n,int *indx,double *b);
double detCov(int nDims,
	      double** Cov, 
	      double** LUCov);

void ludcmp(double ** a,int n,double *d);
void ludcmpInv(double **a,int n,int *indx,double *d);
void allocateMems();
void inverse(double **a,double **y,int n);
void seeErrorMatrix();


void klustasist(int ftno, // number of features
		int clno, // number of cluster+1
		int nodt, // number of spikes
		int* clustpr, // clu 
		int** ftr, //fetures
		int* clu1, // for results
		int* clu2, // for results
		double* error, // for results
		int num_pairs) // number of pairs
{
  int LengthClu; // number of spk for a cluster
  int k,l; // for the find max function
  double q; // for the find max function
  int nDims=ftno-5; // I think this is because the last 5 numbers
                // of the fet files are not used in this program
  double BigOne=(log(2*M_PI))*(double)(nDims/2);
  
  double **LUCov;
  double *Mean;
  double ** Cov;
  double ** InvCov;
  double **Dx;
  double **Y;
  double **JointProb;
  double **CopyErrorMat;
  double **ErrorMat;

  //  allocate memory	
  Mean= new double [nDims]; // means for each feature for a given cell
  Cov= new double* [nDims];
  for(int i=0;i<nDims;i++)
    {Cov[i]= new double [nDims];}
  InvCov= new double* [nDims];
  for(int i=0;i<nDims;i++)
    {InvCov[i]= new double [nDims];}
  Dx= new double* [nodt];  
  for(int i=0;i<nodt;i++)
    {Dx[i]= new double [nDims];} // differentce between a feture for a spike from cell mean for that feature
  JointProb= new double *[nodt];
  for(int i=0;i<nodt;i++)
    {JointProb[i]= new double[clno];}
  Y= new double* [nodt];
  for(int i=0;i<nodt;i++)
    { Y[i]= new double [nDims];}
  LUCov= new double *[nDims+1];
  for(int i=0;i<nDims+1;i++)
    { LUCov[i]= new double [nDims+1]; }
  ErrorMat= new double *[clno];
  for(int i=0;i<clno;i++)
    {ErrorMat[i]= new double [clno];}
  CopyErrorMat= new double *[clno];
  for(int i=0;i<clno;i++)
    {CopyErrorMat[i]= new double[clno];}

  double LogDet;double sum;double LogProp;
  double temp;
  double DetCov; 	
  for (int c=1;c<=clno;c++) // for each cell(c)
    {	
      
      calcMeans(c,
		nDims,
		nodt,
		clustpr,
	        ftr,
		Mean,  
		LengthClu); // assigned in the function 
      
      LogProp=log(LengthClu/(double)nodt); 
      temp=BigOne-LogProp;
      
      if (LengthClu>nDims)
	{
	  fillDx(nDims,nodt,Mean, Dx, ftr); // difference for each spike feature from mean for a given feature
	  fillCovariance(c,nDims,nodt,clustpr,Mean, Cov,ftr,LengthClu); // covariance matrix
	  DetCov=detCov(nDims, Cov, LUCov); // det for covariance matrix
	  inverse(Cov,InvCov,nDims); // inverse of covariance matrix
	  fillY(nDims,nodt,Dx, Y, InvCov); 
	  LogDet=log(DetCov);
	  temp+=LogDet/2;
	  int j;
	  for(int i=0;i<nodt;i++)
	    {
	      sum=0;
	      for (j=0;j<nDims;j++)
		{
		  sum+=Y[i][j]*Dx[i][j];
		}
	      JointProb[i][c-1]=exp(-(sum/2+temp));
	    }
	}
      else
	{	
	  for(int i=0;i<nodt;i++)
	    JointProb[i][c-1]=0;
	}
    }	
  fillJointProb(nodt,clno,JointProb);
  for (int c=0;c<clno;c++)
    {
      for (int j=0;j<clno;j++)
	{
	  CopyErrorMat[c][j]=0;
	  if(c==j)ErrorMat[c][j]=0;
	  else
	    ErrorMat[c][j]=calcMeanColP(j,c+1,nodt,clustpr,JointProb);
	}	
    }
  /*    cout << "Worst 8 Pairs:\n";
	for (int j=0;j<8;j++)
	{
	q=findMax(&k, &l, clno,ErrorMat, CopyErrorMat);
	cout << "Error from "<< k+1 << " to " << l+1 << "="<< q << "\n";
	}
  */
  for (int i=0;i<clno;i++)
    {
      for (int j=0;j<clno;j++)
	{
	  CopyErrorMat[i][j]=0;
	  if (i==0||j==0)
	    ErrorMat[i][j]=0;
	}
    }
    for (int j=0;j<num_pairs;j++)
    {
      q=findMax(&k, &l,clno, ErrorMat, CopyErrorMat);
      clu1[j]= k+1;
      clu2[j]= l+1;
      error[j] = q;
    }
  // free memory;	
  delete[] Mean;
  for(int i=0;i<nDims;i++)
    {delete[] Cov[i];}
  delete[] Cov;
  for(int i=0;i<nDims;i++)
    {delete[] InvCov[i];}
  delete[] InvCov;
  for(int i=0;i<nodt;i++)
    {delete[] Dx[i];} 
  delete[] Dx;
  for(int i=0;i<nodt;i++)
    {delete[] JointProb[i];}
  delete[] JointProb;
  for(int i=0;i<nodt;i++)
    {delete[] Y[i];}
  delete[] Y;
  for(int i=0;i<nDims+1;i++)
    {delete[] LUCov[i]; }
  delete[] LUCov;
  for(int i=0;i<clno;i++)
    {delete[] ErrorMat[i];}
  delete[] ErrorMat;
  for(int i=0;i<clno;i++)
    {delete[] CopyErrorMat[i];}
  delete[] CopyErrorMat;
}
void calcMeans(int clu,
	       int nDims,
	       int nodt,
	       int* clustpr,
	       int** ftr,
	       double* Mean,  
	       int& LengthClu) // assigned in function 
{ 
  int ColumnNo;
  for (int j=0;j<nDims;j++)
    {    Mean[j]=0;}
  LengthClu=0;	
  for (int c=0;c<nodt;c++)	
    { 
      if (clustpr[c]==clu)
	{
	  for (ColumnNo=0 ;ColumnNo<nDims ;ColumnNo++)
	    {
	      Mean[ColumnNo]+=ftr[ColumnNo][c];
	    }
	  LengthClu ++;
	}
    }
  for (int j=0;j<nDims;j++)
    {
      Mean[j]/=LengthClu;
    }
}


void fillDx(int nDims, int nodt,double* Mean, double** Dx, int**ftr)
{
  for(int i=0;i<nodt;i++)
    for(int j=0;j<nDims;j++)
      Dx[i][j]=ftr[j][i]-Mean[j];
}
void fillCovariance(int clu,int nDims, int nodt, int* clustpr, double* Mean, double** Cov,int** ftr, int LengthClu)
{
  int c;
  double Element;
  double temp1,temp2;
  for (int i=0;i<nDims;i++)
    for (int j=0;j<nDims;j++)
      {
	Element=0;
	for (c=0;c<nodt;c++)
	  if (clustpr[c]==clu)
	    {
	      temp1=ftr[j][c]-Mean[j];
	      temp2=ftr[i][c]-Mean[i];
	      Element+=(temp1*temp2);
	    }		
	Cov[i][j]=Element/(LengthClu-1);	
      }
}

double detCov(int nDims,double** Cov, double** LUCov)
{
  double DD;
  double Product;
  double DetCov2;
  for(int i=1;i<nDims+1;i++)
    for(int j=1;j<nDims+1;j++)
      {
	LUCov[i][j]=Cov[i-1][j-1];
      }
  ludcmp(LUCov,nDims,&DD);
  
  Product=1;
  for (int q=1;q<nDims+1;q++)
    {
      Product=Product*LUCov[q][q];
    }
  DetCov2=DD*Product;
  return DetCov2;
}




double calcMeanColP(int Col,int ClustNo,int nodt,int* clustpr, double** JointProb)
{
  int i;
  double Sum=0;double  Mean=0;
  double count=0;
  for (i=0;i<nodt;i++)
    {
      if (clustpr[i]==ClustNo)
	{
	  Sum+=JointProb[i][Col];
	  count++;
	}
    }
  Mean=Sum/count;
  return Mean;
}
double findMax(int *ith ,int *jth,int clno, double** ErrorMat, double** CopyErrorMat)
{
int i ,j;int m,n;
double max;

 m=n=0;
 max=0.;
 for (j=0;j<clno;j++)
   for (i=0;i<clno;i++)
     if (ErrorMat[i][j]>max && CopyErrorMat[i][j]!=1 )
       {
	 max=ErrorMat[i][j];
	 m=i;
	 n=j;
       }
 
 *ith=m;
 *jth=n;
 CopyErrorMat[m][n]=1;
 return max;
}

void fillJointProb(int nodt,int clno, double** JointProb)
{
int i,j;double summ,Sum;

	for(i=0;i<nodt;i++)
	{
	summ=0;
	for (j=0;j<clno;j++)
		{
		summ+=JointProb[i][j];
		}
		if(summ==0)
		{
		JointProb[i][0]=0.00000000000000022204;
		}
	}
	
	for(i=0;i<nodt;i++)
	{
	Sum=0;
		for (j=0;j<clno;j++)
		{
		Sum+=JointProb[i][j];
		}
				
		for (j=0;j<clno;j++)
		{
		JointProb[i][j]/=Sum;
		}
	}
}

void fillY(int nDims, int nodt, double** Dx, double** Y, double** InvCov)
{
  int i,j,m;double Sum;
  for (i=0;i<nodt;i++)
    for (j=0;j<nDims;j++)
      {
	Sum=0;
	for (m=0;m<nDims;m++)
	  {
	    Sum+=Dx[i][m]*InvCov[m][j];
	  }
	Y[i][j]=Sum;
      }
}

 
void lubksb(double **a,int n,int *indx,double * b)
{
	int i,ii=0,ip,j;
	double sum;
	for (i=1;i<=n;i++) {
		ip=indx[i];
		sum=b[ip];
		b[ip]=b[i];
		if (ii)
			for (j=ii;j<=i-1;j++) sum -= a[i][j]*b[j];
		else if (sum) ii=i;
		b[i]=sum;
	}
	for (i=n;i>=1;i--) {
		sum=b[i];
		for (j=i+1;j<=n;j++) sum -= a[i][j]*b[j];
		b[i]=sum/a[i][i];
	}
}


void ludcmp(double **a,int n,double *d)
{
  int i,imax,j,k;
  double big,dum,sum,temp;
  double *vv;
  int *indx;
  vv = new double[n+1];
  indx = new int[n+1];
  *d=1.0;
  for (i=1;i<=n;i++) {
    big=0.0;
    for (j=1;j<=n;j++)
      {
	temp=fabs(a[i][j]);
	if (temp > big) big=temp;
      }
    if (big == 0.0) {
      printf("Singular matrix in routine LUDCMP called by DetCov..\n");
      exit(1);
    }
    vv[i]=1.0/big;
  }
  for (j=1;j<=n;j++) {
    for (i=1;i<=j-1;i++) {
      sum=a[i][j];
      for (k=1;k<=i-1;k++) sum =sum- a[i][k]*a[k][j];
      a[i][j]=sum;
    }
    big=0.0;
    for (i=j;i<=n;i++) {
      sum=a[i][j];
      for (k=1;k<=j-1;k++)
	sum = sum-a[i][k]*a[k][j];
      a[i][j]=sum;
      dum=vv[i]*fabs(sum);
      if ( dum >= big) {
	imax=i;
	big=dum;
      }
    }
    if (j != imax) {
      for (k=1;k<=n;k++) {
	dum=a[imax][k];
	a[imax][k]=a[j][k];
	a[j][k]=dum;
      }
      *d = -(*d);
      vv[imax]=vv[j];
    }
    indx[j]=imax;
    if (a[j][j] == 0.0) a[j][j]=TINY;
    if (j != n) {
      dum=1.0/(a[j][j]);
      for (i=j+1;i<=n;i++) a[i][j]=a[i][j]*dum;
    }
  }
  delete[] vv;
  delete[] indx;
}
void inverse(double **a,double **y,int n)
{
  int i,j,*indx;
  double d,*col,**aa;
  indx= new int [n+1];
  col= new double[n+1];
  aa= new double* [n+1];
  for(i=1;i<=n;i++) 
    {
      aa[i]= new double [n+1];
    }
  for(i=0;i<n;i++)
    for(j=0;j<n;j++) aa[i+1][j+1]=a[i][j];
  ludcmpInv(aa,n,indx,&d);
  for(j=0;j<n;j++)
    {
      for(i=1;i<=n;i++) col[i]=0.0;
      col[j+1]=1;
      lubksb(aa,n,indx,col);
      for(i=1;i<=n;i++) y[i-1][j]=col[i];
    }
  delete[] indx;
  delete[] col;
  for(i=1;i<=n;i++)
    {
      delete[] aa[i];
    }
  delete[] aa;
}
void ludcmpInv(double **a,int n,int *indx,double *d)
{
	int i,imax,j,k;
	double big,dum,sum,temp;
	double *vv;
	vv= new double [n+1];
	*d=1.0;
	for (i=1;i<=n;i++) {
		big=0.0;
		for (j=1;j<=n;j++)
			if ((temp=fabs(a[i][j])) > big) big=temp;
		if (big == 0.0) {
		  printf("Singular matrix in routine LUDCMP");
		  exit(1);
		}
		vv[i]=1.0/big;
	}
	for (j=1;j<=n;j++) {
		for (i=1;i<j;i++) {
			sum=a[i][j];
			for (k=1;k<i;k++) sum -= a[i][k]*a[k][j];
			a[i][j]=sum;
		}
		big=0.0;
		for (i=j;i<=n;i++) {
			sum=a[i][j];
			for (k=1;k<j;k++)
				sum -= a[i][k]*a[k][j];
			a[i][j]=sum;
			if ( (dum=vv[i]*fabs(sum)) >= big) {
				big=dum;
				imax=i;
			}
		}
		if (j != imax) {
			for (k=1;k<=n;k++) {
				dum=a[imax][k];
				a[imax][k]=a[j][k];
				a[j][k]=dum;
			}
			*d = -(*d);
			vv[imax]=vv[j];
		}
		indx[j]=imax;
		if (a[j][j] == 0.0) a[j][j]=TINY;
		if (j != n) {
			dum=1.0/(a[j][j]);
			for (i=j+1;i<=n;i++) a[i][j] *= dum;
		}
	}
delete[] vv;
}
 
