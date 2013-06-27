/* add to load whl file */
#include "xnsubs.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define NMARKCL 1 /* non marged cluster */
#define ARTFCL 0 /* non marged cluster */
#define MAX_CH 128
#define MAX_CL 200
#define MAX_FT 128


#define OWX 5 /* feaure from end for whlx */
#define OWY 4 /* feaure from end for whly */
#define OWZ 3 /* feaure from end for degree */


#define ASK_X 200
#define ASK_Y 400
#define ASK_HEI 60


int ftadd=2;


#define mabs(x) (((x)>0)?(x):(-(x)))

int mwinx,mwiny;
int nbit;



int *ft1,*ft2,*clust,*fto1,*fto2,*clustpr;
int **ftr;
long int *respo;
int clpo,clpopr;

char normfl;
float std1,std2,ma1,ma2; /* std deviations and means */

float mstd2disp=40.;

void load_data(FILE *fpf);
void show_points(void);
void norm_points(void);
void load_clust(char clnm[]);
void load_res(char resnm[]);


void Klustassistmy();
void allocateMemsone();

int nodt;
int mawi,suwi;
float st1[MAX_FT],me1[MAX_FT];

int chno,slen,sbef,mul;
FILE *fpseg;

int ftno;
int clmask[MAX_CL];

int lac;
char **lav;


int smrate;


int ftp1,ftp2;
int xz1,yz1;
int stdxp,stdxn,stdyp,stdyn;

int winsx,winsy;


int whllen,whl_fl=0;
float *whlx,*whly;
float *whl_speed,*whl_fiar;
float whl_spt=5,whl_dir=180,whl_dra=180;

void selectcl(FILE *fpfet,char clnm[]);

int palette[MAX_COLORS];

void mcolor(int cl,int win)
{
  setcolor(palette[cl],win);
}


void setpalette()
{
  int i;
  palette[0]=0;
  palette[1]=1;
  palette[2]=31;
  palette[3]=17;
  palette[4]=28; 

  palette[5]=19;


  palette[6]=12;
  palette[7]=23;
  palette[8]=29;
  palette[9]=10;
  palette[10]=11;
  palette[11]=22;
  palette[12]=7;
  palette[13]=9;
  palette[14]=30;
  palette[15]=8;
  palette[16]=5;
  palette[17]=13;
  palette[18]=16;
  palette[19]=24;
  palette[20]=25;
  palette[21]=26;
  palette[22]=27;
  palette[23]=15;
 palette[24]=20;
  for(i=25;i<MAX_COLORS;i++) palette[i]=i;
}


#define CRLN 5 /* cross lenght */

putcross(int xx,int yy,int color)
{
  setcolor(color,mawi);
 line(xx-CRLN,yy,xx+CRLN,yy,mawi);
 line(xx,yy-CRLN,xx,CRLN+yy,mawi);
}

#define HIC 1    /* mark color */
#define MAXEDG 100 /* max edges */
#define BACGC 0 /* bacground color*/



void poliredraw(int polipo,int polix[], int poliy[], int cl)
{
  int i;
  for(i=0;i<polipo;i++)
    {
      putcross(polix[i],poliy[i], cl);
      if (i>0)
	{
	  setcolor(cl,mawi);
	  line(polix[i-1],poliy[i-1],polix[i],poliy[i],mawi);
	}
    }
}

int giveline(int x1,int y1,int x0,int y0, int x)
{
 float m;
 int res;
 m=(float)(y1-y0)/(float)(x1-x0);
 res=(int)(m*(float)(x-x0))+y0; 
 return res;

}

int givesm(int po, int pop,int px[], int py[],int x)
{
int res;
if (px[po]==px[pop]) 
	  {
	    if (py[po]<py[pop]) res=py[po];
	      else  res=py[pop];
	  } else res=giveline(px[po],py[po],px[pop],py[pop],x);
return res;
}

int givebg(int po, int pop,int px[], int py[],int x)
{
int res;
if (px[po]==px[pop]) 
	  {
	    if (py[po]>py[pop]) res=py[po];
	      else  res=py[pop];
	  } else res=giveline(px[po],py[po],px[pop],py[pop],x);
return res;
}

findoneside(int minx, int maxx, int px[], int py[],int pp, int po, int pop,int stp,
	    char fl,int rs[], int rb[])
{
  int ppx[MAXEDG],ppy[MAXEDG],ppp,i,pxorv,fipo,pyorv;
  char rect,recfl;

  for(i=minx;i<=maxx;i++)
    {
      if ((i>=px[pop])&&(i<=px[po]))
	{
	if (fl)
	rs[i-minx]=givesm(po,pop,px,py,i);
	else rb[i-minx]=givebg(po,pop,px,py,i);	   
	}
      else {
	ppx[0]=pxorv=px[po];
	ppy[0]=pyorv=py[po];
	ppp=1;
	do {
	  pop=po;
	  po=po+stp;
	  if (po<0) po=pp-1;
	  if (po>=pp) po=0;
	  if ((ppp==1)&&(px[po]<pxorv))
	    {
	      recfl=1;
	      if (((fl)&&(pyorv>py[po]))||((!fl)&&(pyorv<py[po])))
		rect=1; else rect=0;
	    } else if (ppp==1) recfl=0;

	  if (recfl)
	    {
	    if (rect)
	    { /* simple non convex case */
	      if (px[po]<pxorv) {ppx[ppp]=px[po];ppy[ppp++]=py[po];}
	      else if (ppp>1) 
		{ 
		  ppx[ppp]=px[po];ppy[ppp++]=py[po];
		  find_points(ppp,ppx,ppy);
		}
	    } else
	      { /* backward non convex */
		if (px[po]<px[pop])
		  {
		    fipo=po;
		    ppx[0]=px[po];
		    ppy[0]=py[po];
		    ppp=1;
		    do {
		      pop=po;
		      po=po-stp;
		      if (po<0) po=pp-1;
		      if (po>=pp) po=0;
		      ppx[ppp]=px[po];
		      ppy[ppp++]=py[po];
		    } while(px[po]>px[fipo]);
		    find_points(ppp,ppx,ppy);
		    pop=po;
		    i=px[pop];
		    po=fipo;
		  }

	      }
	  }
	} while (i>px[po]);
	if (fl)
	rs[i-minx]=givesm(po,pop,px,py,i);
	else rb[i-minx]=givebg(po,pop,px,py,i);
      }
    }

}



find_points(int pp,int px[], int py[])
{

  int minx,maxx,imax,imin,*rs,*rb;
  int i,j,k,stp,pxorv,ii;
  int po,p1,p2,pop,poo;
  float m;

  minx=maxx=px[0];imin=imax=0;
  for(i=1;i<pp;i++)
    {
      if (minx>px[i])
	{ minx=px[i];imin=i;}
      if (maxx<px[i])
	{ maxx=px[i];imax=i;}
    }

  rs=(int*)malloc((maxx-minx+1)*sizeof(int));
  rb=(int*)malloc((maxx-minx+1)*sizeof(int));
  if ((rs==NULL)||(rb==NULL)) {
    printf("ERROR allocating buffer\n");
    exit(1);
  }

  po=pop=imin;
  p1=((imin+1)>=pp)?0:imin+1;
  p2=((imin-1)<0)?pp-1:imin-1;
  if (py[p1]<py[p2]) {stp=1;po=p1;poo=p2;} else {stp=-1;po=p2;poo=p1;}

  findoneside(minx,maxx,px,py,pp,po,pop,stp,1,rs,rb);
  stp=stp*-1;po=poo;pop=imin;
  findoneside(minx,maxx,px,py,pp,po,pop,stp,0,rs,rb);
  
  for(i=0;i<nodt;i++)
    {
      if ((ft1[i]>=minx)&&(ft1[i]<=maxx))
	{
	  if((ft2[i]>=rs[ft1[i]-minx])&&(ft2[i]<=rb[ft1[i]-minx]))
	    clust[i]=clust[i]|0x8000;
	}
    }



  free(rb);
  free(rs);
}


find_ss_points(int pp,int px[], int py[])
{
  int i;
  find_points(pp,px,py);
  for(i=0;i<nodt;i++)
    {
    

      if (((clust[i]&0x8000)>0)&&((clust[i]&0xfff)!=ARTFCL)&&
	  (clmask[(clust[i]&0xfff)-1])) clust[i]=clpo;
      clust[i]&=0xfff;
    } 
      clmask[clpo-1]=1;clpo++;
}



find_onecl_points(int pp,int px[], int py[])
{
  int i;
  int msk[MAX_CL],smask[MAX_CL];

  smask[0]=0;msk[0]=0;
  for(i=1;i<clpo-1;i++) {smask[i]=1;msk[i]=clmask[i];}
  select_cl(msk,smask,1);


  find_points(pp,px,py);
  for(i=0;i<nodt;i++)
    {
      if (((clust[i]&0x8000)>0)&&((clust[i]&0xfff)!=ARTFCL)&&
	  (msk[(clust[i]&0xfff)-1])) clust[i]=clpo;
      clust[i]&=0xfff;
    } 
      clmask[clpo-1]=1;clpo++;
}


find_delete_points(int pp,int px[], int py[],int uu)
{
  int i;
  find_points(pp,px,py);
  for(i=0;i<nodt;i++)
    {
      if (((clust[i]&0x8000)>0)&&((clust[i]&0xfff)!=ARTFCL)&&
	  (clmask[(clust[i]&0xfff)-1])) clust[i]=uu;
      clust[i]&=0xfff;
    } 
}


find_cmplx_points(int pp,int px[], int py[])
{
  int i,clw,j,clpoo;
  char *clu;
  clu=(char*)malloc((clpo)*sizeof(char));
  for(i=0;i<clpo;i++) clu[i]=0;
  find_points(pp,px,py);
  for(i=0;i<nodt;i++)
    {
      if((clust[i]&0x8000)>0) {
	clw=(clust[i]&0xfff);
	clu[clw]=clu[clw]|1;
      } else  clu[clw]=clu[clw]|2;
    } 

  clpoo=clpo;
  for(j=NMARKCL;j<clpoo;j++)
    {
      if (clu[j]==3)
	{
	  for(i=0;i<nodt;i++)
	    {
	      if ((clust[i]&0xfff)==ARTFCL) continue;
	      
	      if(((clust[i]&0x8000)>0)&&(clmask[(clust[i]&0xfff)-1])&&
		 ((clust[i]&0xfff)==j)) clust[i]=clpo;
	    }
	  clmask[clpo]=1;clpo++; 
	}
    }

  for(i=0;i<nodt;i++) clust[i]&=0xfff;

}






#define PI 3.14159265358979323846

/*reconsruct value of signal */
int value(int num_sampl,int *sampl,double t)
{
  int i,j,ugro;
  double sz,sz1,sina,sinb,sinc;
  
  if ((t>=0)&&(t<num_sampl)&&(t-(int)(t)==0))
    {
      return sampl[(int)(t)];
    }
  sina=sin(PI*t);
  sinb=sin(PI*(t+1));
  
  for(i=0,sz1=0.0;i<num_sampl;i++)
    {
      for(j=-1,sz=0.0;j<2;j++)
	{
	  ugro=j*num_sampl;
	  if ((mabs(ugro-i)%2)==0) sinc=sina; else sinc=sinb;
	  sz+=sinc/((t-(double)(i+ugro)) );
	  
	}
      sz1+=sampl[i]*sz;
    }
  return (int)(sz1/PI);
}


get_freqi(int clid,double *hz,int *noel)
{
 int i,no;
 long int lastres;
  for(i=no=0;i<nodt;i++)
    {
      if (clust[i]==clid) no++;
    }
  *noel=no;
  *hz=(double)no/((double)respo[nodt-1]*(double)smrate/1000000.);

  
}


disp_means(int which,int winx,int winy, float scale,int clpol,int mask[],
	   int fromdisp,int todisp)
{
  int i,j,k,imul,indx,max;
  int *sa[MAX_CH],*sm[MAX_CH], nopr[MAX_CH],pos,clc;
  short inpbf[MAX_CH];
  int fromcl,nrow,ncol;
  float sq,m1,m2,t;
  char str[100],fl;
  int reax,reay,x1,x2,y1,y2,inosm;
  int sptall,skrow,skcol,alldr;
  int xpos,ypos,tmp;
  int colpo[MAX_CL];
  int min,indmax,indmin,mmax;
  int spk_skip; /* number of spikes to skip before displaying another one */

  /* modification by haj 22/March/2000 */
  /* instead of reading each spike, the routine now freads only those spikes
     which are to be displayed.  otherwise, it increments spk_skip.  before
     fread'ing the spike wave data, it fseeks (current_position + spk_skip * 
     spike_datasize)
  */

  double hz;
  int noev;

  for(i=1,j=2;i<clpo-1;i++)
    if (mask[i]) colpo[i+1]=j++;
  
  fromcl=2;

  if (which) {
    sq=sqrt((float)(chno*(clpol-fromcl)));
    ncol=(int)sq-1;
    nrow=(int)(sq/(float)chno);
    if (nrow==0) nrow=1;
    while (nrow*ncol<(clpol-fromcl)) ncol++;
  }
  else{
    ncol=1;
    nrow=1;
  }

 
  inosm=slen*mul;
  sptall=800;
  skcol=50;
  skrow=50;
  

  reax=ncol*inosm+skcol*(ncol-1);
  reay=nrow*sptall*chno+skrow*(nrow-1)+sptall/2;
  m1=(float)winx/(float)reax;
  m2=(float)winy/(float)reay;

  for(j=0;j<chno;j++)
  {
    sa[j]=(int*)malloc(slen*sizeof(int*));
    sm[j]=(int*)malloc(slen*sizeof(int*)*mul);
  }

  for(i=0;i<clpo;i++)
    nopr[i]=0;


  rewind(fpseg);
  pos=0;
  alldr=0;
  spk_skip=0;
  while(!feof(fpseg)) {
    clc=clust[pos];
    
    if ((clc!=ARTFCL)&&
	(mask[clc-1])&&
	(nopr[clc]<todisp)&&
	(nopr[clc]>=fromdisp)) {

      if (spk_skip) 
	fseek(fpseg,2*chno*slen*spk_skip,SEEK_CUR);
      spk_skip=0;

      for(i=0;i<slen;i++) {
	if (feof(fpseg)) goto L1;  
	if (fread(inpbf,2,chno,fpseg)==0) goto L1;
	for(j=0;j<chno;j++) {
	  sa[j][i]=inpbf[j]-nbit;
	}
      }
    
      for(i=0;i<slen;i++) {
	for(k=0;k<mul;k++) {
	  for(j=0;j<chno;j++)   {
	    t=(double)i+(double)k/(double)mul;
	    sm[j][i*mul+k]=value(slen,sa[j],t)*scale;
	  }
	}
      }
      fl=1;
      for(j=0;j<chno;j++) {
	for(i=(sbef-1)*mul+1;i<(sbef+1)*mul;i++)
	  if ((fl)||(min>sm[j][i]))
	    {
	      indx=i;min=sm[j][i];
	      fl=0;
	    } 
      }
      indx=sbef*mul-indx;

      if (which) {
	xpos=(colpo[clc]-fromcl)%ncol*(skcol+inosm);
	ypos=((colpo[clc]-fromcl)/ncol)*(skrow+sptall*chno)+sptall/2;
	setcolor(2,suwi);
      } 
      else {
	ypos=sptall/2;
	xpos=0;
	mcolor(colpo[clc],suwi);
      }
	
      line((xpos+sbef*mul)*m1,ypos*m2,(xpos+sbef*mul)*m1,(ypos+sptall*chno)*m2,suwi);
	
      for(j=0;j<chno;j++) {
	for(i=1;i<inosm;i++) {
	  x2=xpos+i+indx;
	  y2=ypos+(j)*sptall-sm[j][i];  
	  x1=xpos+i-1+indx;
	  y1=ypos+(j)*sptall-sm[j][i-1];  
	  line(x1*m1,y1*m2,x2*m1,y2*m2,suwi);
	}
      }
      nopr[clc]++;
      alldr++;
      if (chech_event()) break;
    } else {
      spk_skip++;
    }

    if (nopr[clc]<fromdisp) nopr[clc]++;
    
    pos++;
    if (pos>=nodt) goto L1;
    if (alldr>=(todisp-fromdisp)*(clpol-fromcl)) break;
  }

 L1:
  if (which)
    {
      setcolor(1,suwi);
      j=1;
      for(i=fromcl;i<clpol;i++)
      {
	xpos=(i-fromcl)%ncol*(skcol+inosm)+inosm/2;
	ypos=((i-fromcl)/ncol)*(skrow+sptall*chno)+sptall/4+sptall*chno;
	while(!mask[j]) j++;
	if (j<clpo-1)
	  {
	    sprintf(str,"%i",j+1);
	    outtextxy(xpos*m1,ypos*m2,str,suwi);
	    get_freqi(j+1,&hz,&noev);
	    sprintf(str,"%i",noev);
	    outtextxy(xpos*m1+2,ypos*m2+15,str,suwi);
	    sprintf(str,"%3.2lfHz",hz);
	    outtextxy(xpos*m1+2,ypos*m2+30,str,suwi);
	    j++;
	  } else break;
      }
    }
  else
    {
      j=1;
      for(i=fromcl;i<clpol;i++)
      {
	while(!mask[j]) j++;
	if (j<clpo-1)
	  {
	    
	    mcolor(i,suwi);
	    line(20+i*20,30,20+i*20,50,suwi);
	    sprintf(str,"%i",j+1);
	    outtextxy(10+i*20,70,str,suwi);
	    j++;
	   
	  } else break;
      }
        
    }
        
  for(j=0;j<chno;j++) { free(sa[j]);free(sm[j]);}
}






show_means(int polipo, int polix[], int poliy[])
{
 int evewin,eve,winx,winy,xx,yy,mkey,i,j,k;
 char ch,dispst;
 float scale;
 int msk[MAX_CL],dclno,smask[MAX_CL];
 int fromd,tod,dispfl,resfl;


 if (nbit==2048)
   scale=1.;
 else scale=.1;

 suwi=1;
 winx=mwinx;
 winy=mwiny;
 dispst=1;
 msk[0]=0;

 for(i=1;i<clpo-1;i++) msk[i]=clmask[i];

 for(i=1,dclno=2;i<clpo-1;i++) if (msk[i]) dclno++;

 open_window(10,30,winx,winy,"Waveform","Waveform",lac,lav,suwi);
 dispfl=0;
 resfl=1;
 while(1) {
   if (!dispfl) eve=next_event(&evewin); else {eve=0;evewin=suwi;}
   if ((eve==EXPOSE)||(dispfl)) {
     if (evewin==mawi) {
       show_points();
       poliredraw(polipo,polix,poliy, HIC);
     }
     if ((evewin==suwi)||(dispfl)) {
       if (resfl) {
	 fromd=0;
	 tod=40;
	 clearwindow(suwi);
       }
       disp_means(dispst,winx,winy,scale,dclno,msk,fromd,tod);
       dispfl=0;
       resfl=0;
     }
   }
   else if (eve==CHCONF) {
     if (evewin==mawi)
       norm_points();
     else if (evewin==suwi) { 
       getwinsize(&winx,&winy,suwi);
     }
   }
   else if (eve==MOUPR) {
     mousecoord(&xx,&yy,&mkey,suwi);
     break;
   }
   else if(eve==KEYPR) {
     getkey(&ch);
     if (ch=='i') scale*=1.5;
     else if (ch=='d') scale=scale/1.5;
     if ((ch=='i')||(ch=='d')) {
       resfl=1;
       dispfl=1;
     }
     if (ch=='t') {
       smask[0]=0;
       for(i=1;i<clpo-1;i++) smask[i]=1;
       select_cl(msk,smask,2);
       for(i=1,dclno=2;i<clpo-1;i++) if (msk[i]) dclno++;
       resfl=1;
     }
     if (ch=='o') {
       if (dispst==1) dispst=0; else dispst=1;
       resfl=1;
       dispfl=1;
     }
     if (ch=='c') {
       fromd=tod;tod+=40;
       dispfl=1;
     }
     if (ch=='m') {
       fromd=tod;tod+=40;
       clearwindow(suwi);
       dispfl=1;
     }
   }
 }
 close_window(suwi);
}

#define CLSEL_EF 4
select_cl(int clm[],int selmask[],int win)
{
static char **mnm;
char mask[MAX_CL+CLSEL_EF];
int i,j,cx,cy,nmask,rpos,mclpo,maxrow;
int fivefl=0,it;

mclpo=clpo-1;
maxrow=12;

nmask=mclpo+CLSEL_EF;
if (nmask>maxrow)
  {cx=maxrow;cy=nmask/maxrow;}
else {cx=nmask;cy=1;}

while(cx*cy<nmask) cy++;

mnm=(char**)malloc((cx*cy)*sizeof(char*));

for(i=0;i<cx*cy;i++)
  {

    mnm[i]=(char*)malloc(20);

    if (i<mclpo){
      mask[i]=clm[i];
      sprintf(mnm[i],"%i",i+1);
    }
    else { 
      mask[i]=0;
    }
    
 
  }

 strcpy(mnm[mclpo],"All");
 strcpy(mnm[mclpo+1],"None");
 strcpy(mnm[mclpo+2],"Five");
strcpy(mnm[mclpo+3],"Done");
for(i=mclpo+4;i<cx*cy;i++) strcpy(mnm[i],"");

select_out(win,cx,cy,mask,mnm, "Cluster Select",lac,lav);

while(1)
  {
    select_wait(win,&i,&j);
    rpos=j*cx+i;
    if (rpos<mclpo)
      {
	it=(fivefl)?rpos+6:rpos+1;
	it=(it<=mclpo)?it:mclpo;
	for (i=rpos;i<it;i++)
	  clm[i]=mask[i]=(mask[i])?0:1;
      }

    if (rpos==mclpo) for(i=0;i<mclpo;i++) clm[i]=mask[i]=1;
    if (rpos==mclpo+1) for(i=0;i<mclpo;i++) clm[i]=mask[i]=0;
    if (rpos==mclpo+2) fivefl=(fivefl)?0:1;
   
    if (rpos==mclpo+3) break;

    for(i=0;i<mclpo;i++) clm[i]=mask[i]=mask[i]*selmask[i];
    mask[mclpo+2]=fivefl;

    select_update(win,cx,cy,mask,mnm);
   
  }
for(i=0;i<cx*cy;i++) free(mnm[i]);
free(mnm);
close_window(win);
}



select_one_cl(int win)
{
  static char **mnm;
  char mask[MAX_CL];
  int i,j,cx,cy,nmask,rpos,mclpo, maxrow;


  mclpo=clpo-2;
  maxrow=10;

  nmask=mclpo+1;
  if (nmask>maxrow)
    {cx=maxrow;cy=nmask/maxrow;}
  else {cx=nmask;cy=1;}

  while(cx*cy<nmask) cy++;

  mnm=(char**)malloc((cx*cy)*sizeof(char*));

  for(i=0;i<cx*cy;i++)
    {

      mnm[i]=(char*)malloc(20);

      if (i<mclpo){
	mask[i]=0;
	sprintf(mnm[i],"%i",i+2);
      }
      else { 
	mask[i]=0;
      }
 
    }
  strcpy(mnm[mclpo],"Cancel");
  for(i=mclpo+1;i<cx*cy;i++) strcpy(mnm[i],"");

  select_out(win,cx,cy,mask,mnm, "Which Cluster",lac,lav);
  while(1)
    {
      select_wait(win,&i,&j);
      rpos=j*cx+i;
      if (rpos<=mclpo) break;
  }
  close_window(win);

  for(i=0;i<cx*cy;i++) free(mnm[i]);
  free(mnm);

  if (rpos<mclpo) return rpos+2;
  else return 0;
}





void select_chan(int *ch1, int *ch2)
{
static char **mnm;
char mask[MAX_CL+10];
int i,j,cx,cy,nmask,rpos,mclpo, maxrow;
 int c1,c2,cn,noext;


maxrow=10;
cn=2;
c1=*ch1;c2=*ch2;

 noext=5;


nmask=ftno+noext;
if (nmask>maxrow)
  {cx=maxrow;cy=nmask/maxrow;}
else {cx=nmask;cy=1;}

while(cx*cy<nmask) cy++;

mnm=(char**)malloc((cx*cy)*sizeof(char*));

for(i=0;i<cx*cy;i++)
  {

    mnm[i]=(char*)malloc(20);

    if (i<ftno){
      if ((i==c1)||(i==c2))
	mask[i]=1; else mask[i]=0;
      sprintf(mnm[i],"%i",i);
    }
    else { 
      mask[i]=0;
    }
    
 
  }

strcpy(mnm[ftno+3],"Cancel");
strcpy(mnm[ftno+4],"Done");
strcpy(mnm[ftno],"xy");
strcpy(mnm[ftno+1],"xt");
strcpy(mnm[ftno+2],"xdeg");
for(i=ftno+noext;i<cx*cy;i++) strcpy(mnm[i],"");

select_out(1,cx,cy,mask,mnm, "test",lac,lav);

while(1)
  {
    select_wait(1,&i,&j);
    rpos=j*cx+i;
    if (rpos<ftno)
      {
	if (mask[rpos]) 
	  {
	    cn--;
	    mask[rpos]=0;
	    if (c1==rpos) c1=c2;
	  }else {
	    if (cn<2) 
	      {
		mask[rpos]=1;
		if (cn==1) c2=rpos; else c1=rpos;
		cn++;
	      }
	  }
      }
 


    if (rpos==ftno) 
      {
	*ch1=ftno-OWX;
	*ch2=ftno-OWY;
	break;
      }


    if (rpos==ftno+1) 
      {
	*ch2=ftno-OWX;
	*ch1=ftno-ftadd-1;
	break;
      }

    if (rpos==ftno+2) 
      {
	*ch1=ftno-OWX;
	*ch2=ftno-OWZ;
	break;
      }


   if (rpos==ftno+3) break;

    if (rpos==ftno+4) 
      {
	if (cn==2)
	  {
	    *ch1=c1;*ch2=c2;break;
	  }
      }
    select_update(1,cx,cy,mask,mnm);
  }
close_window(1);
for(i=0;i<cx*cy;i++) free(mnm[i]);
free(mnm);

}




delcl(int maskfl, int win)
{
int clma[MAX_CL],smask[MAX_CL];
int i,j,k,mclpo;

mclpo=clpo-1;
for(i=0;i<mclpo;i++)
  if ((i>0)&&(maskfl==1))
    clma[i]=clmask[i]; 
  else clma[i]=0;

smask[0]=0;
for(i=1;i<mclpo;i++) smask[i]=1;
select_cl(clma,smask,win);

for (j=mclpo-1;j>0;j--)
  {
    if (! clma[j]) continue;
    k=j+NMARKCL;
    for(i=0;i<nodt;i++)
      {
	if (clust[i]==k) clust[i]=NMARKCL;
	else if (clust[i]>k) clust[i]--;
      }
    clpo--;
  }

}


mergecl(int maskfl,int win)
{
int clma[MAX_CL],smask[MAX_CL];
int i,j,k,mclpo;

mclpo=clpo-1;
for(i=0;i<mclpo;i++)
  if ((maskfl==1)&&(i>0))
    clma[i]=clmask[i];
  else  clma[i]=0;

smask[0]=0;
for(i=1;i<mclpo;i++) smask[i]=1;
select_cl(clma,smask,win);

for (j=mclpo-1;j>0;j--)
  {
    if (! clma[j]) continue;
    

    for(k=j-1;k>0;k--)
      {
	if (! clma[k]) continue;
	
	for(i=0;i<nodt;i++)
	  {
	    if (clust[i]==j+NMARKCL) clust[i]=k+NMARKCL;
	    else if (clust[i]>j+NMARKCL) clust[i]--;
	  }
	if (maskfl)
	  clmask[j]=0;
	clpo--;
	break ;
      }
    j=k+1;
   
  }

}



restore_artf()
{

  int i,j,k;

  for(i=0;i<nodt;i++)
    {
      if (clust[i]==ARTFCL) clust[i]=NMARKCL;
    } 

}




void load_cl(char clnm[])
{
  int cl,i,j,k,po;
  FILE *fpcl;

  fpcl=fopen(clnm,"r");
  if (fpcl==NULL)
    {
      printf("error opening file\n");
      exit(1);
    }

  if(fscanf(fpcl,"%i",&clpo)!=1)
    {
      printf("%i Error reading cluster file\n");
      exit(1);
    }
  clpo++;
  po=0;
 
  while(!feof(fpcl))
    {
      clustpr[po]=clust[po];
      if(fscanf(fpcl,"%i",&clust[po++])!=1) break;
      
     }
  fclose(fpcl);

}

undo_cl()
{
  int i,j;

  for(i=0;i<nodt;i++)
    {
      j=clustpr[i];
      clustpr[i]=clust[i];
      clust[i]=j;
    }
  j=clpopr;
  clpopr=clpo;
  clpo=j;
}



void selectcl(FILE *fpfet,char clnm[])
{

int eve,xx,yy,mkey,i,j,k;
char state,redrfl;
int smask[MAX_CL];
int kmask[MAX_CL+1];
int polix[MAXEDG];
int poliy[MAXEDG];
int polipo,eve1;
char ch,clsf,first;
 int evewin,clid,fl;
 char speed_t[100];

for(i=0;i<clpo;i++)
  clmask[i]=1;


first=1;
redrfl=0;
polipo=0;
state='n';
clsf=0;
 
 while(1)
    {

      if (!redrfl) eve=next_event(&evewin); else eve=NOEV;
      if ((eve==EXPOSE)||(redrfl))
	{
	
	  if (first)
	    {
	      
	      ftp2=1;

	      select_chan(&ftp1,&ftp2);

	      new_features();
	      norm_points();
	      first=0;
	    }
	  else
	    {
	      show_points();
	      poliredraw(polipo,polix,poliy, HIC);
	      redrfl=0;
	    }
	}
      if (eve==CHCONF)
	{
	  if (!first)
	    norm_points();
	}
      if (eve==MOUPR)
	{

	  mousecoord(&xx,&yy,&mkey,mawi);
	  if ((mkey==1)&(!clsf))
	    {
	      putcross(xx,yy, HIC);
	      polix[polipo]=xx;
	      poliy[polipo]=yy;
	      if (polipo!=0)
		{
		  setcolor(HIC,mawi);
		  line(polix[polipo-1],poliy[polipo-1],polix[polipo],poliy[polipo],mawi);
		}
	      polipo++;
	    }
	  if ((mkey==4)&&(polipo>0))
	    {
	      if (!clsf) polipo--;   else clsf=0;
	      putcross(polix[polipo],poliy[polipo], BACGC);
	      if (polipo>0)
		{
		  setcolor(BACGC,mawi);
		  line(polix[polipo-1],poliy[polipo-1],polix[polipo],poliy[polipo],mawi);
		}
	    }
	  if ((mkey==2)&&(polipo>2))
	    {
	      polix[polipo]=polix[0];
	      poliy[polipo]=poliy[0];
	      setcolor(HIC,mawi);
	      line(polix[polipo-1],poliy[polipo-1],polix[polipo],poliy[polipo],mawi); 
	      clsf=1;
	    }
	} 
      if (eve==KEYPR)
	{

	  
	  getkey(&ch);


	  if (ch=='S') {

	    getstring(ASK_X,ASK_Y,ASK_HEI,"Speed ask","Speed threshold [5]?  ",
		       speed_t,lac,lav,1);
	    if (sscanf(speed_t,"%f",&whl_spt)!=1) whl_spt=5;

	    fill_posofres();
	    new_features();
	    norm_points();
	    redrfl=1;
	  }

	 
	  if (ch=='R') {


	    getstring(ASK_X,ASK_Y,ASK_HEI,"Degree","Degree[0]?  ",
		       speed_t,lac,lav,1);

	    if (sscanf(speed_t,"%f",&whl_dir)!=1) whl_dir=0;

	    getstring(ASK_X,ASK_Y,ASK_HEI,"Degree range","Degree range[20]?  ",
		       speed_t,lac,lav,1);

	    if (sscanf(speed_t,"%f",&whl_dra)!=1) whl_dra=20;

	    fill_posofres();
	    new_features();
	    norm_points();
	    redrfl=1;
	  }




	  if (ch=='E') {
	    discrim_anal();
	    ftp1=ftno-1;
	    ftp2=ftno-2;
	    new_features();
	    norm_points();
	    redrfl=1;
	  }

	  if (ch=='k') {
	    save_cl(clnm);
	    for(i=smask[0]=1,clmask[0]=0;i<clpo-1;i++) clmask[i]=smask[i]=1;
	    select_cl(clmask,smask,1);
	    for(i=kmask[0]=fl=0;i<clpo-1;i++)
	      {
		kmask[i+1]=clmask[i];
		if (clmask[i]>0) { fl=1;}
	      }
	    if (fl)
	      {
		clid=select_one_cl(1);
		if (clid>1) 
		  Klustassistmy1(kmask,clid,clmask);
	      }
	   
	  }


	  if (ch=='K') {
	    save_cl(clnm);
	    for(i=clmask[0]=0;i<clpo-1;i++) smask[i]=1;
	    select_cl(clmask,smask,1);
	    for(i=kmask[0]=fl=0;i<clpo-1;i++) 
	      if ((kmask[i+1]=clmask[i])>0) fl=1;
	    if (fl)
	      Klustassistmy(kmask);
	   
	  }

	  if (ch=='e') {
	    discrim_anal();
	    if (whl_fl)
	      ftp1=ftno-ftadd-1; 
	    else
	      ftp1=ftno-3;

	    ftp2=ftno-2;
	    new_features();
	    norm_points();
	    redrfl=1;
	  }

	  if (ch=='r')
	    {
	      redrfl=1;
	    }
	  if (((ch=='d')||(ch=='D'))&&(clpo>(NMARKCL+1))&&(!clsf))
	    {
	     
	      saveprevcl();
	      if (ch=='d')
		delcl(0,1);
	      else 
		delcl(1,1);

	      redrfl=1;
	    }

	  if ((ch=='x')&&(clpo>(NMARKCL+1))&&(!clsf))
	    {
	      saveprevcl();
	      switch_cluster();
	      redrfl=1;
	    }
	  if ((ch=='X')&&(clpo>(NMARKCL+1))&&(!clsf))
	    {
	      saveprevcl();
	      switch_cluster1();
	      redrfl=1;
	    }

	  if (((ch=='g')||(ch=='G'))&&(clpo>(NMARKCL+2)))
	    {
	      saveprevcl();
	      if (ch=='g')
		mergecl(0,1);
	      else
		mergecl(1,1);

	      redrfl=1;
	    }
	  if (ch=='U')
	    {
	      saveprevcl();
	      restore_artf();
	      redrfl=1;

	    }
	  
	  if (ch=='m')
	    {
	      show_means(polipo,polix,poliy);
	    }

	  if (ch=='i')
	    {
	      show_isi_correl(1,polipo,polix,poliy);
	    }

	  if (ch=='j')
	    {
	      show_isi_correl(2,polipo,polix,poliy);
	    }

	  if (ch=='C')
	    {
	      show_isi_correl(0,polipo,polix,poliy);
	    }

	  if ((ch=='a')&&(!clsf))
	    {
	      show_many_correl(polipo,polix,poliy);
	    }

	  if ((ch=='f')&&(!clsf))
	    {
	      find_some_correl(polipo,polix,poliy);
	    }

	  if ((ch=='I')&&(clpo>(NMARKCL+1)))
	    {
	      saveprevcl();
	      isi_select();
	      redrfl=1;
	    }


	  if (ch=='t')
	    {
	      for(i=0;i<clpo-1;i++) smask[i]=1;
	      select_cl(clmask,smask,1);
	    }

	  if (ch=='h')
	    {
	      select_chan(&ftp1,&ftp2);	 
	      new_features();
	      norm_points();
	   }
	  if ((ch=='c')&&(clsf))
	    {
      	      saveprevcl();
	      clsf=0;
	      find_cmplx_points(polipo,polix,poliy);
	      redrfl=1;
	      polipo=0;
	    }
	  if ((ch=='s')&&(clsf))
	    {
	      saveprevcl();
	      clsf=0;
	      find_ss_points(polipo,polix,poliy);
	      redrfl=1;
	      polipo=0;
	    }

	  if ((ch=='o')&&(clsf))
	    {
	      saveprevcl();
	      clsf=0;
	      find_onecl_points(polipo,polix,poliy);
	      redrfl=1;
	      polipo=0;
	    }

	  if ((ch=='d')&&(clsf))
	    {
	      saveprevcl();
	      clsf=0;
	      find_delete_points(polipo,polix,poliy,NMARKCL);
	      redrfl=1;
	      polipo=0;
	    }

	  if ((ch=='a')&&(clsf))
	    {
	      saveprevcl();
	      clsf=0;
	      find_delete_points(polipo,polix,poliy,ARTFCL);
	      norm_points();
	      redrfl=1;
	      polipo=0;
	    }

          if (ch=='w') 
	    {
	      save_cl(clnm);
	      redrfl=1;
	    }

	  if (ch=='l') 
	    {
	      load_cl(clnm);
	      redrfl=1;
	    }

	  if (ch=='u')
	    {
	      undo_cl();
	      redrfl=1;
	    }
	  if (ch=='q') return;
	}
    }
}


saveprevcl()
{
  int i;
      for(i=0;i<nodt;i++)
	clustpr[i]=clust[i];
  clpopr=clpo;
  

}

void show_points(void)
{
  int i,dicl,dcl[MAX_CL],seg[MAX_CL],xw,yw;
  char st[100];


  
  dicl=0;
  for(i=0;i<clpo-1;i++)
    {
      if (clmask[i]) { dcl[i]=dicl+1;seg[dicl]=i+1;dicl++;}
    }
  clearwindow(mawi);
  for(i=0;i<dicl;i++)
    {
      mcolor(i+2,mawi);
      line(10+20*i,10,10+20*i,30,mawi);
      sprintf(st,"%i",seg[i]);
      outtextxy(5+20*i,40,st,mawi);
    }
  for(i=0;i<nodt;i++)
    {
      if (clust[i]==ARTFCL) continue; /* artefact */

      if (!clmask[clust[i]-1]) continue;
      mcolor(dcl[clust[i]-1]+1,mawi);
      putpoint(ft1[i],ft2[i],mawi);
     /*  putpoint(ft1[i]-1,ft2[i],mawi);
     putpoint(ft1[i]+1,ft2[i],mawi);
      putpoint(ft1[i],ft2[i]-1,mawi);
      putpoint(ft1[i],ft2[i]+1,mawi);*/
    }

  mcolor(WHITE,mawi);
  getwinsize(&xw,&yw,mawi);
  line(xz1,0,xz1,yw,mawi);
  line(0,yz1,xw,yz1,mawi);

  if (normfl=='s')
    {
      line(stdxp,0,stdxp,yw,mawi);
      line(0,stdyp,xw,stdyp,mawi);
      line(stdxn,0,stdxn,yw,mawi);
      line(0,stdyn,xw,stdyn,mawi);
    }
}


void norm_points(void)
{
  int min1,min2,max1,max2,xw,yw,i;
  float maxf1,maxf2,minf1,minf2,xwf,ywf,conf,xwb,ywb;
  min1=max1=fto1[0];min2=max2=fto2[0];
/*  if (normfl=='n') */
    {
      for(i=1;i<nodt;i++)
	{
	  if (clust[i]==ARTFCL) continue;
	  if (fto1[i]>max1) max1=fto1[i]; 
	  if (fto1[i]<min1) min1=fto1[i]; 
	  if (fto2[i]>max2) max2=fto2[i]; 
	  if (fto2[i]<min2) min2=fto2[i]; 
	}
      getwinsize(&xw,&yw,mawi);
      minf1=(float)min1;
      minf2=(float)min2;
      maxf1=(float)max1;
      maxf2=(float)max2;
      xwf=(float)xw*0.95;
      ywf=(float)yw*0.95;
      xwb=(float)xw*0.025;
      ywb=(float)yw*0.025;

      for(i=0;i<nodt;i++)
	{
	  ft1[i]=(int)(((float)fto1[i]-minf1)*xwf/(maxf1-minf1))+xwb;
	  ft2[i]=(int)(((float)fto2[i]-minf2)*ywf/(maxf2-minf2))+ywb;
	}
    }
 /* else {
  getwinsize(&xw,&yw,mawi);
  xwf=(float)xw/2./mstd2disp;
  ywf=(float)yw/2./mstd2disp;
  for(i=0;i<nodt;i++)
	{
	  ft1[i]=(int)(((float)fto1[i]-ma1)*xwf/(std1))+xw/2+xwb;
	  ft2[i]=(int)(((float)fto2[i]-ma2)*ywf/(std2))+yw/2+ywb;
	}

  }*/
  
  xz1=(int)((ma1-minf1)*xwf/(maxf1-minf1))+xwb;
  yz1=(int)((ma2-minf2)*ywf/(maxf2-minf2))+xwb;
  if (normfl=='s')
    {
      conf=2.;
      stdxp=(int)((ma1+conf*std1-minf1)*xwf/(maxf1-minf1))+xwb;
      stdyp=(int)((ma2+conf*std2-minf2)*ywf/(maxf2-minf2))+ywb;
      stdxn=(int)((ma1-conf*std1-minf1)*xwf/(maxf1-minf1))+xwb;
      stdyn=(int)((ma2-conf*std2-minf2)*ywf/(maxf2-minf2))+ywb;
    }
}




fill_posofres()
{

  int idx,idy,idz,cmpr,degfl,i,tm;
  float degf,degt,deg;

  degf=whl_dir-whl_dra;
  degt=whl_dir+whl_dra;


  idx=ftno-OWX;
  idy=ftno-OWY;
  idz=ftno-OWZ;

  cmpr=32*16;

  

 for(i=0;i<nodt;i++)
   {
     tm=respo[i];
     tm=tm/cmpr;

     deg=whl_fiar[tm];
     degfl=0;
     if ((deg>=degf)&&(deg<=degt)) degfl=1;
     else {
       deg=(deg<degf)?deg+360:deg-360;
       if ((deg>degf)&&(deg<degt)) degfl=1;
     }

     
     if ((tm>=0)&&((tm)<whllen)&&(whl_speed[tm]>whl_spt)&&(degfl))
	{
	  ftr[idx][i]=(int)(whlx[tm]*50.);
	  ftr[idy][i]=(int)(whly[tm]*50.);
	  ftr[idz][i]=(int)(whl_fiar[tm]);
	} else  ftr[idx][i]=ftr[idy][i]=ftr[idz][i]=-1;
   }
}



load_whl(char nm[])
{
  FILE *fpwhl;
  float x,y;
  int i,j,no;
  int avi,ofs;
  float pixmul,rtime,*fiar,fi,dx,dy,msp;


  pixmul=0.45;
  avi=16;
  ofs=8;
  rtime=ofs*2*32*.8/1000.; 


  fpwhl=fopen(nm,"r");

  if (fpwhl==NULL)
    { fprintf(stderr,"WHL file opening error\n");exit(1);}


  whllen=0;
 while(!feof(fpwhl))
    {
      if (fscanf(fpwhl,"%f %f",&x,&y)!=2) break;
      whllen++;
    }

 rewind(fpwhl);
 whlx=(float*)calloc(whllen,sizeof(float));
 whly=(float*)calloc(whllen,sizeof(float));
 whl_speed=(float*)calloc(whllen,sizeof(float));
 whl_fiar=(float*)calloc(whllen,sizeof(float));

if ((whlx==NULL)||(whly==NULL)||(whl_speed==NULL)||(whl_fiar==NULL))
    { fprintf(stderr,"memory alloction error\n");exit(1);}


 for(i=0;i<whllen;i++)
      if (fscanf(fpwhl,"%f %f",&whlx[i],&whly[i])!=2) break;


 for(i=0;i<whllen-avi-1;i++)
   {
     for(j=-avi,no=0,msp=dx=dy=0.;j<avi;j++)
       {
	 if (((i+j-ofs)>0)&&((i+j+ofs)<whllen)
	      &&(whlx[i+j-ofs]!=-1.)&&(whlx[i+j+ofs]!=-1.)&&(whly[i+j-ofs]!=-1.)&&(whly[i+j+ofs]!=-1.))
	   {

	     msp+=sqrt((whlx[i+j+ofs]-whlx[i+j-ofs])*(whlx[i+j+ofs]-whlx[i+j-ofs])+
		      (whly[i+j+ofs]-whly[i+j-ofs])*(whly[i+j+ofs]-whly[i+j-ofs]));

	     dx+=whlx[i+j+ofs]-whlx[i+j-ofs];
	     dy+=whly[i+j+ofs]-whly[i+j-ofs];
	     no++;
	   }
       }
     if (no>0)
       {
	 whl_speed[i]=msp/(float)no/rtime*pixmul;
	 fi=(dx==0.)? fi=dy/fabsf(dy)*M_PI/2.:atan(dy/dx); 
	 if (dx<0) fi+=M_PI;
	 else if (dy<0) fi+=2.*M_PI;
	 whl_fiar[i]=fi*180./M_PI;
       }
     else { whl_speed[i]=-1.; whl_fiar[i]=-1.;}
   }

 fill_posofres();



}

void load_data(FILE *fpf)
{
  int cl,i,j,k,po;

  rewind(fpf);

 if ((fscanf(fpf,"%i",&ftno)!=1)||(ftno<1))
   {
     printf("Not Proper feature file\n"); exit(1);
   }


 if (whl_fl) ftadd=5; /* if whl is loaded add 4 more features */
  else ftadd=2;
 

 ftno+=ftadd;


  ftr=(int**)calloc(ftno,sizeof(int*));
  if (ftr==NULL)
    {
      printf("error allocating memory\n");
      exit(1);
    }

  for(i=0;i<ftno;i++)
    {
  
      ftr[i]=(int*)calloc(nodt,sizeof(int));
      if (ftr[i]==NULL)
	 {
	   printf("error allocating memory\n");
	   exit(1);
	 }
    }


  
  for(po=0;po<nodt;po++)
    {
     
      for(i=0;i<ftno;i++)
	{
	  if (i<ftno-ftadd)
	    {
	      if(fscanf(fpf,"%i",&ftr[i][po])!=1) 
		{
		  printf("Error fet file ended soon than clu file %i %i %i\n",po,i,ftr[0][po-1]);
		  exit(1);
		}
	    }
	  else
	    {
	      ftr[i][po]=0;
	    }
	}
    }
}

new_features()
{
  fto1=ftr[ftp1];
  fto2=ftr[ftp2];
  std1=st1[ftp1];
  std2=st1[ftp2];
  ma1=me1[ftp1];
  ma2=me1[ftp2];
}


void load_clust(char clnm[])
{
  int cl,i,j,k,po;
  FILE *fpcl;
  nodt=0;

  fpcl=fopen(clnm,"r");
  if (fpcl==NULL)
    {
      printf("error opening file\n");
      exit(1);
    }

  if(fscanf(fpcl,"%i",&clpo)!=1)
    {
      printf("%i Error reading cluster file\n");
      exit(1);
    }

  while(!feof(fpcl))
    {
      if(fscanf(fpcl,"%i",&cl)!=1) break;
      nodt++;
    }

  clpo++;
  rewind(fpcl);
  if(fscanf(fpcl,"%i",&clpo)!=1)
    {
      printf("%i Error reading cluster fill\n");
      exit(1);
    }
 clpo++;
  ft1=(int*)malloc(nodt*sizeof(int));
  if (ft1==NULL)
    {
      printf("error allocating memory\n");
      exit(1);
    }
  ft2=(int*)malloc(nodt*sizeof(int));
  if (ft2==NULL)
    {
      printf("error allocating memory\n");
      exit(1);
    }

  fto1=(int*)malloc(nodt*sizeof(int));
  if (fto1==NULL)
    {
      printf("error allocating memory\n");
      exit(1);
    }
  fto2=(int*)malloc(nodt*sizeof(int));
  if (ft2==NULL)
    {
      printf("error allocating memory\n");
      exit(1);
    }

  clust=(int*)malloc(nodt*sizeof(int));
  if (clust==NULL)
    {
      printf("error allocating memory\n");
      exit(1);
    }

  clustpr=(int*)malloc(nodt*sizeof(int));
  if (clustpr==NULL)
    {
      printf("error allocating memory\n");
      exit(1);
    }



  po=0;
 
  while(!feof(fpcl))
    {
      
      if(fscanf(fpcl,"%i",&clust[po])!=1) break;
      clustpr[po]=clust[po++];
      if (clust[po-1]>clpo) 
	{
	  fprintf(stderr,"Warning wrhong CLU id!!!\n",clust[po-1]);
	  clustpr[po-1]=clust[po-1]=1;;
	}
     }
  fclose(fpcl);

}









void load_res(char resnm[])
{


  int cl,i,j,k,po;
  FILE *fpres;

  fpres=fopen(resnm,"r");
  if (fpres==NULL)
    {
      printf("error opening file\n");
      exit(1);
    }

  respo=(long int*)malloc(nodt*sizeof(long int));
  if (respo==NULL)
    {
      printf("error allocating memory\n");
      exit(1);
    }

  po=0;
 
  while(!feof(fpres))
    {
      if (po==nodt) break;
      
      if(fscanf(fpres,"%li",&respo[po])!=1) break;
      po++;

     }
  fclose(fpres);
}



save_cl(char clnm[])
{
  FILE *fpclo;
  int i;

  fpclo=fopen(clnm,"w");
  if (fpclo==NULL)
    {
      printf("error opening file\n");
      exit(1);
    }
  fprintf(fpclo,"%i\n",clpo-1);
  for(i=0;i<nodt;i++)
    {

      if (clust[i]>clpo)
	{
	  fprintf(stderr,"Warning wrhong CLU id!!!\n",clust[i]);
	  clust[i]=1;
	}
      fprintf(fpclo,"%i\n",clust[i]);
    }
  fclose(fpclo);

}



isi_calc(int *clust, long int *respo,int nbin,int binln,int hist[],int clid,int nodt,int *max)
{

  int i,j,k,diff;
  long int prevtm;



  for(i=0;i<2*nbin+1;i++) hist[i]=0;


  for(i=0;i<nodt;i++)
    if (clust[i]==clid) {
      prevtm=respo[i];
      break;
    }
 
  while(i<nodt)
    {
      if (clust[i]==clid)
	{
	  diff=(respo[i]-prevtm)/binln;
	  if (diff<=nbin) { hist[nbin+diff]++;hist[nbin-diff]++;}
	  prevtm=respo[i];
	}
      i++;
    }

  for(i=0;i<2*nbin+1;i++)
    {
      if ((i==0)||(*max<hist[i])) *max=hist[i];
    }
  if (*max==0) *max=1;
}


calc_hist_param(int nbin,int max,int winx,int winy,
		int win,int *wx,int *wy,int *sx,int *sy,float *stp)
{
  *wx=4*winx/5;
  *sx=winx/10;

  *wy=4*winy/5;
  *sy=winy/10;
  *stp=*wx/2./(float)nbin;
}

draw_hist(int hist[],int nbin,int max,int ofx,int ofy,int winx,int winy,int win)
{
  int wx,wy,sx,sy,i;
  float stp;

 
  calc_hist_param( nbin, max, winx, winy,win,&wx,&wy,&sx, &sy,&stp);
  sx+=ofx;winy+=ofy;
  for(i=0;i<2*nbin+1;i++)
    {
 
      line(sx+stp*i,winy-sy,sx+stp*i,winy-(sy+hist[i]*wy/max),win);
      line(sx+stp*i,winy-(sy+hist[i]*wy/max),sx+stp*(i+1),winy-(sy+hist[i]*wy/max),win);
      line(sx+stp*(i+1),winy-sy,sx+stp*(i+1),winy-(sy+hist[i]*wy/max),win);
    }
 

}

draw_isi_grid(int nbin,int max,int winx,int winy,int ofx,int ofy,int win)
{

  int wx,wy,sx,sy,i;
  float stp;
 
  setcolor(2,win); 

  calc_hist_param( nbin, max, winx, winy,win,&wx,&wy,&sx, &sy,&stp);
  sx+=ofx;winy+=ofy;
  line(sx,winy-sy,sx+wx,winy-sy,win);

  line(sx+wx/2,winy-sy,sx+wx/2,winy-sy+15,win); /* zero */

  for(i=1;i<6;i++)
    line(sx+wx/6*i,winy-sy,sx+wx/6*i,winy-sy+10,win); 

  for(i=1;i<30;i++)
    line(sx+wx/30*i,winy-sy,sx+wx/30*i,winy-sy+5,win); 

  outtextxy(sx-30,winy-10,"-30msec",win);
  outtextxy(sx+wx-10,winy-10,"30msec",win);
}

draw_corr_grid(int nbin,int max,int winx,int winy,int ofx,int ofy,int win)
{

  int wx,wy,sx,sy,i;
  float stp;
 
  setcolor(2,win); 

  calc_hist_param( nbin, max, winx, winy,win,&wx,&wy,&sx, &sy,&stp);
  sx+=ofx;winy+=ofy;
  line(sx,winy-sy,sx+wx,winy-sy,win);

  line(sx+wx/2,winy-sy,sx+wx/2,winy-sy+15,win); /* zero */

  for(i=1;i<4;i++)
    line(sx+wx/4*i,winy-sy,sx+wx/4*i,winy-sy+10,win); 

  for(i=1;i<20;i++)
    line(sx+wx/20*i,winy-sy,sx+wx/20*i,winy-sy+5,win); 

  outtextxy(sx-30,winy-10,"-50msec",win);
  outtextxy(sx+wx-10,winy-10,"50msec",win);
}


draw_corrmany_grid(int nbin,int max,int winx,int winy,int ofx,int ofy,int win)
{

  int wx,wy,sx,sy,i;
  float stp;
 
  setcolor(2,win); 

  calc_hist_param( nbin, max, winx, winy,win,&wx,&wy,&sx, &sy,&stp);
  sx+=ofx;winy+=ofy;
  line(sx,winy-sy,sx+wx,winy-sy,win);

  line(sx+wx/2,winy-sy,sx+wx/2,winy-sy+10,win); /* zero */

   for(i=1;i<10;i++)
     if (i!=5)
       line(sx+wx/10*i,winy-sy,sx+wx/10*i,winy-sy+5,win); 

}



show_isi_correl(int which,int polipo, int polix[], int poliy[])
{

  int i,j,k;
  int max,clid,clid1,clid2,clida,clidb;
  int hist[250];
  char st[100];
  int nbin;
  int islen;
  int binln;
  int winx=600,winy=300;
  int eve,evewin,xx,yy,mkey,winln,wintm;
  char ch;

  if (which==1)
    {
      nbin=100;
      islen=30000;
     
    }else if (which==0){
      islen=50000;
      nbin=50;
      
    }else {
      islen=50000;
      nbin=50;
      wintm=10000;
      winln=wintm/smrate;
    }
  suwi=1;
  binln=islen/smrate/nbin;
  
  if (which==1)
    {
      clid=select_one_cl(suwi);
      if (clid==0) return;
      isi_calc(clust,respo,nbin,binln,hist,clid,nodt,&max);
      sprintf(st,"ISI histogram of cluster %i",clid);
      open_window(100,200,winx,winy,st,"ISI",lac,lav,suwi);
    }else if (which==0){

      clid1=select_one_cl(suwi);
      if (clid2==0) return;

      clid2=select_one_cl(suwi);
      if (clid2==0) return;

      correl_calc(clust,respo,nbin,binln,hist,clid1,clid2,nodt,&max);

      sprintf(st,"Cross correlation of clusters %i and %i",clid1,clid2);
      open_window(100,200,winx,winy,st,"Cross Corr",lac,lav,suwi);
    } else {
      clida=select_one_cl(suwi);
      if (clida==0) return;

      clidb=select_one_cl(suwi);
      if (clidb==0) return;

      clid2=select_one_cl(suwi);
      if (clid2==0) return;

      correl_calc2(clust,respo,nbin,binln,hist,clida,clidb,clid2,winln,nodt,&max);
      sprintf(st,"Joint cross correlation of clusters %i;%i and %i",clida,clidb,clid2);
      open_window(100,200,winx,winy,st,"Cross Corr",lac,lav,suwi);

    }


 while(1)
   {
     
     eve=next_event(&evewin);
     if (eve==EXPOSE)
	{

	
	  /*  if (evewin==suwi)*/
	    {
	      setcolor(2,suwi); 
	      draw_hist(hist,nbin,max,0,0,winx,winy,suwi);
	      if (which==1)
	      draw_isi_grid(nbin,max,winx,winy,0,0,suwi);
	      else draw_corr_grid(nbin,max,winx,winy,0,0,suwi);
	    }
	    if (evewin==mawi)
	    {
	      show_points();
	      poliredraw(polipo,polix,poliy, HIC);
	    }
	}
     else if (eve==CHCONF)
	{
	  if (evewin==mawi)
	  norm_points();
	  else if (evewin==suwi)
	    { 
	      getwinsize(&winx,&winy,suwi);
	      clearwindow(suwi);
	     }

	}
     else if (eve==MOUPR)
       {
	 mousecoord(&xx,&yy,&mkey,suwi);
	 break;
       }
     
     else if(eve==KEYPR)
     {
	 getkey(&ch);
       }     
   }

 close_window(suwi);

}




isi_select()
{

  int i,j,k,diff,isi,prevpo,clid;
  long int prevtm;
  char str[100];
  suwi=1;
  clid=select_one_cl(suwi);

  getstring(100,100,50,"","ISI time in micro sec?",str,lac,lav,suwi);
  sscanf(str,"%i",&isi);
  isi=isi/smrate;


  for(i=0;i<nodt;i++)
    if (clust[i]==clid) {
      prevtm=respo[i];
      prevpo=i;
      break;
    }
  
  while(i<nodt)
    {
      if (clust[i]==clid)
	{
	  diff=respo[i]-prevtm;
	  if (diff<isi) {
	    clust[prevpo]=clust[i]=clpo;
	    
	  }
	  prevtm=respo[i];
	  prevpo=i;
	}
      i++;
    }
  clpo++;
}



#define mabs(x) (((x)>0)?(x):(-(x)))



next_po(int *pox,int clidx,long int *tmx,int *clust,long int *respo)
{
  while(1)
    {
      (*pox)++;
      if (*pox>=nodt) {
	return -1;
      }
      if(clust[*pox]==clidx)
	{
	  *tmx=respo[*pox]; 
	  break;
	}
    }
 return 0;
}


next_tm1(long int *tma,long int *tmb,int tmwin,int clida,int clidb,long int *tm1,
	 int *clust,long int *respo, int *poa,int *pob)
{
 while(1)
   {
    
     if (*tma<*tmb)
       {
    	 if (next_po(poa,clida,tma,clust,respo)==-1) return -1;
       }else if (next_po(pob,clidb,tmb,clust,respo)==-1) return -1;

     if (mabs(*tma-*tmb)<tmwin) {
       *tm1=((*tma)+(*tmb))/2;
       break;
     }
   }
 return 0;
}




correl_calc(int *clust, long int *respo,int nbin,int binln,int hist[],int clid1,int clid2,
	    int nodt,int *max)
{

  int i,j,k,diff,po1,po2,ppo2;
  long int tm1,tm2;



  for(i=0;i<2*nbin+1;i++) hist[i]=0;

  po1=po2=0;
  next_po(&po2,clid2,&tm2,clust,respo);
  next_po(&po1,clid1,&tm1,clust,respo);
  
  ppo2=po2;
  while(1)
    {

      if(mabs(tm2/binln-tm1/binln)<nbin)
	{
	  hist[tm2/binln-tm1/binln+nbin]++;
	  if (next_po(&po2,clid2,&tm2,clust,respo)==-1)
	    {
	      tm2=respo[nodt-1]+binln*nbin;
	    }
	}
      else if (tm2<tm1)
      {
	if (next_po(&po2,clid2,&tm2,clust,respo)==-1) goto ki;
	ppo2=po2;

      }else{
	if (next_po(&po1,clid1,&tm1,clust,respo)==-1) 
	  goto ki;
	
	po2=ppo2;
	tm2=respo[po2];
	
      }
    }
    ki:
  for(i=0;i<2*nbin+1;i++)
    {
      if ((clid1==clid2)&&(i==nbin)) continue; /* in case of autocorrelation
						  ignore maximum */
      if ((i==0)||(*max<hist[i])) *max=hist[i];
    }
  if (*max==0) *max=1;
 if (clid1==clid2) {
   hist[nbin]=(*max)*2;
   *max=2*(*max);
 }
}


correl_calc2(int *clust, long int *respo,int nbin,int binln,int hist[],int clida,int clidb,
	    int clid2,int tmwin,int nodt,int *max)
{

  int i,j,k,diff,po1,po2,ppo2,poa,pob;
  long int tm1,tm2,tma,tmb;



  for(i=0;i<2*nbin+1;i++) hist[i]=0;

  poa=0;
  next_po(&poa,clida,&tma,clust,respo);

  pob=0;
  next_po(&pob,clidb,&tmb,clust,respo);
  
  if (next_tm1(&tma,&tmb,tmwin,clida,clidb,&tm1,clust,respo,&poa,&pob)==-1) goto ki;


  po2=0;
  next_po(&po2,clid2,&tm2,clust,respo);
  
  ppo2=po2;


  while(1)
    {

      if(mabs(tm2/binln-tm1/binln)<nbin)
	{
	  hist[tm2/binln-tm1/binln+nbin]++;
	  if (next_po(&po2,clid2,&tm2,clust,respo)==-1)
	    {
	      tm2=respo[nodt-1]+binln*nbin;
	    }
	}
      else if (tm2<tm1)
      {
	if (next_po(&po2,clid2,&tm2,clust,respo)==-1) goto ki;
	ppo2=po2;

      }else{
	if (next_tm1(&tma,&tmb,tmwin,clida,clidb,&tm1,clust,respo,&poa,&pob)==-1) 
	  goto ki;
	
	po2=ppo2;
	tm2=respo[po2];
	
      }
    
    }
    ki:
  for(i=0;i<2*nbin+1;i++)
    {
      if ((i==0)||(*max<hist[i])) *max=hist[i];
    }
  if (*max==0) *max=1;
}

draw_many_corr_hist(int suwi,int dclno,int nbin, int binln,int winx,int winy, int ind[])
{

int i,j,hist[250];
int wx,wy,max;
 char st[100];

  for(i=0;i<dclno;i++)
    {
      for(j=i;j<dclno;j++)
	{
	  correl_calc(clust,respo,nbin,binln,hist,ind[i],ind[j],nodt,&max);
	  wx=winx/dclno*i;
	  wy=winy/dclno*(dclno-j-1);
	  setcolor(2,suwi); 
	  draw_hist(hist,nbin,max,wx,wy,winx/dclno,winy/dclno,suwi);
	  draw_corrmany_grid(nbin,max,winx/dclno,winy/dclno,wx,wy,suwi);
	}
      sprintf(st,"%i",ind[i]);
      setcolor(5,suwi);
      outtextxy(winx/dclno*(i+0.5),winy-8,st,suwi);
      outtextxy(3,winy-winy/dclno*(i+0.5),st,suwi);
    }


}





show_many_correl(int polipo, int polix[], int poliy[])
{

  int i,j,k;
  int clid,clid1,clid2;
  char st[100];
  int nbin;
  int islen;
  int binln;
  int winx=mwinx,winy=mwiny;
  int eve,evewin,xx,yy,mkey;
  char ch;
  int msk[MAX_CL],smask[MAX_CL],dclno;
  int ind[MAX_CL];
  int wxo,wyo;
  int redrfl;



  smask[0]=0;msk[0]=0;
  for(i=1;i<clpo-1;i++) {smask[i]=1;msk[i]=clmask[i];}
  select_cl(msk,smask,1);
  for(i=1,dclno=0;i<clpo-1;i++)
    if (msk[i]){
      ind[dclno]=i+1;
      dclno++;
    }

  islen=50000;
  nbin=50;

  suwi=1;
  binln=islen/smrate/nbin;
  
 

  sprintf(st,"Cross correlation of clusters");
  open_window(10,10,winx,winy,st,"Cross Corr",lac,lav,suwi);
  redrfl=0;
 while(1)
   {
      if ((redrfl)||((eve=next_event(&evewin))==EXPOSE))
	{

	  if ((!redrfl)&&(evewin==mawi))
	    {
	      show_points();
	      poliredraw(polipo,polix,poliy, HIC);
	    }

	  if ((redrfl)||(evewin==suwi))
	    {
	      clearwindow(suwi);
	      draw_many_corr_hist(suwi,dclno,nbin,binln,winx,winy,ind);
	    }
	  redrfl=0;
	      
	}
      else if (eve==CHCONF)
	{
	  if (evewin==mawi)
	  norm_points();
	  else if (evewin==suwi)
	    { 
	      
	      wxo=winx;wyo=winy;
	      getwinsize(&winx,&winy,suwi);

	     }

	}
     else if (eve==MOUPR)
       {
	 mousecoord(&xx,&yy,&mkey,suwi);
	 break;
       }
     
     else if(eve==KEYPR)
     {
	 getkey(&ch);

	 if (ch=='d')
	   {
	      saveprevcl();
	      delcl(0,suwi+1);
	      
	       /* reduce cluster no if some of the last clusters were deleted */

	       for(i=1,dclno=0;i<clpo-1;i++)
		 if (msk[i]){
		   ind[dclno]=i+1;
		   dclno++;
		 }

	   }
	 if (ch=='g')
	   {
	      saveprevcl();
	      mergecl(0,suwi+1);
	      
	       /* reduce cluster no if some of the last clusters were deleted */

	       for(i=1,dclno=0;i<clpo-1;i++)
		 if (msk[i]){
		   ind[dclno]=i+1;
		   dclno++;
		 }

	   }
	 if (ch=='t')
	   {
	     smask[0]=0;msk[0]=0;
	     for(i=1;i<clpo-1;i++) {smask[i]=1;msk[i]=clmask[i];}
	     select_cl(msk,smask,suwi+1);
	     for(i=1;i<clpo-1;i++) clmask[i]=msk[i];


	     for(i=1,dclno=0;i<clpo-1;i++)
	       if (msk[i]){
		 ind[dclno]=i+1;
		 dclno++;
	       }
	   }
	 if (ch=='u')
	   {
	      

	     undo_cl();
	    
	     redrfl=1;
	   }

     }     
   }

 close_window(suwi);

}

calc_assym(int hist[],int nbin,float *re1,float *re2, float *re3,int afl)
{

  int i,j,k,bl,no;
  float mbl,ref,mrate,crate;

  for(i=0,bl=no=0;i<nbin/5;i++)
    {
      bl+=hist[i]+hist[2*nbin-i];
      no+=2;
    }
  mbl=(float)bl/(float)no;
  /* auto corrrelation flag*/
  bl=(afl)?0:hist[nbin];
  for(i=1,no=0;i<2;i++)
    {
      bl+=hist[i+nbin]+hist[nbin-i];
      no+=2;
    }

  if (mbl>0.)
   ref=(float)bl/(float)no/mbl;
  else ref=1.;

   for(i=3,bl=no=0,mrate=0.;i<10;i++)
    {
      /*crate=(float)hist[i+nbin]/mbl;
      if (crate>mrate) mrate=crate;
      crate=(float)hist[i-nbin]/mbl;
      if (crate>mrate) mrate=crate;*/
      bl=hist[nbin-i]+hist[i+nbin];
      no=no+2;
    }
   if (mbl>0.)
   mrate=(float)bl/(float)no/mbl;
   else mrate=0.;

   
   
   if (mbl<.4) {
     *re1=*re3=0.;
     *re2=1.;
   }
   else {
     if (ref==0.) *re1=mrate/0.000001;
     else *re1=mrate/ref;
     *re2=ref;
     *re3=mrate;
   }
}






void sortd(int n,float ra1[],int sp1[])
   
   {
    int l,j,ir,i,rri;
    float rra;
    float *ra;
    int *sp;
    ra=ra1-1;
    sp=sp1-1;
    
    l=(n >> 1)+1;
    ir=n;
    for(;;) {
        if (l>1)
        { rra=ra[--l];rri=sp[l];}
         else {
	        rra=ra[ir];
		rri=sp[ir];
		ra[ir]=ra[1];
		sp[ir]=sp[1];
		if (--ir ==1) {
		     ra[1]=rra;
		     sp[1]=rri;
		     return;
	         }
	 }	   
         i=l;
	 j=l << 1;
	 while (j<=ir) {
             if (j<ir &&  ra[j] > ra[j+1] ) j++;
	     if (rra > ra[j] ) {
	         ra[i]=ra[j];
		 sp[i]=sp[j];
		 j+= (i=j);
		 }
		 else j=ir+1;
           }
           ra[i]=rra;
	   sp[i]=rri;
}
}



draw_some_corr_hist(int suwi,int ncor,int nbin, int binln,int winx,int winy, int ind[],int hisid[],int hisi[],int hisj[],int morepo,float hisst[],int nxdisp,int nydisp,int tclma[])
{

int i,ii,j,hist[250],ip,jp;
int wx,wy,max;
char st[100];
int ndisp;
int wyd,wxd,colo; 

 ndisp=nxdisp*nydisp;

 wxd=winx/nxdisp;
 wyd=winy/nydisp;


 for(i=morepo*ndisp,ii=0;(i<ncor)&&(i<ndisp+morepo*ndisp);i++,ii++)
   {
     ip=hisi[hisid[i]];
     jp=hisj[hisid[i]];
     if ((tclma[ind[ip]-1])&&(tclma[ind[jp]-1])) colo=4;
	 else colo=2;

     correl_calc(clust,respo,nbin,binln,hist,ind[ip],ind[jp],nodt,&max);
     wx=wxd*(ii%nxdisp);
     wy=wyd*(ii/nxdisp);
     setcolor(colo,suwi);
     draw_hist(hist,nbin,max,wx,wy,(int)wxd,(int)wyd,suwi);
     draw_corrmany_grid(nbin,max,wxd,wyd,wx,wy,suwi);

      sprintf(st,"%i-%i",ind[ip],ind[jp]);
      setcolor(2,suwi);
      outtextxy(wx,wy+wyd*0.1,st,suwi);
   
      sprintf(st,"%3.2e3",hisst[i]);
      setcolor(2,suwi);
      outtextxy(wx,wy+wyd*0.2,st,suwi);

}

}



#define CCSEL_EX 8
select_cl_for_correl(int clm[],int selmask[],int win,int *caltp,int *astyp)
{
static char **mnm;
char mask[MAX_CL+CCSEL_EX];
int i,j,cx,cy,nmask,rpos,mclpo,maxrow;
int fivefl=0,it;
 int retv=0;
 int nosel;
 static int reffl=0;

mclpo=clpo-1;
maxrow=12;

nmask=mclpo+CCSEL_EX;
if (nmask>maxrow)
  {cx=maxrow;cy=nmask/maxrow;}
else {cx=nmask;cy=1;}

while(cx*cy<nmask) cy++;

mnm=(char**)malloc((cx*cy)*sizeof(char*));

for(i=0;i<cx*cy;i++)
  {

    mnm[i]=(char*)malloc(20);

    if (i<mclpo){
      mask[i]=clm[i];
      sprintf(mnm[i],"%i",i+1);
    }
    else { 
      mask[i]=0;
    }
    
 
  }

 strcpy(mnm[mclpo],"All");
 strcpy(mnm[mclpo+1],"None");
 strcpy(mnm[mclpo+2],"Five");

 if (reffl)  
   strcpy(mnm[mclpo+3],"Refr");
 else  strcpy(mnm[mclpo+3],"Burs");
  mask[mclpo+3]=reffl;

strcpy(mnm[mclpo+4],"Comb");
strcpy(mnm[mclpo+5],"1All");
strcpy(mnm[mclpo+6],"Auto");

for(i=mclpo+7;i<cx*cy;i++) strcpy(mnm[i],"");

select_out(win,cx,cy,mask,mnm, "Cluster Select",lac,lav);

while(1)
  {
    select_wait(win,&i,&j);
    rpos=j*cx+i;
    if (rpos<mclpo)
      {
	it=(fivefl)?rpos+6:rpos+1;
	it=(it<=mclpo)?it:mclpo;
	for (i=rpos;i<it;i++)
	  clm[i]=mask[i]=(mask[i])?0:1;
      }

    if (rpos==mclpo) for(i=0;i<mclpo;i++) clm[i]=mask[i]=1;
    if (rpos==mclpo+1) for(i=0;i<mclpo;i++) clm[i]=mask[i]=0;
    if (rpos==mclpo+2) fivefl=(fivefl)?0:1;

    if (rpos==mclpo+3) reffl=(reffl)?0:1;
   

    for(i=nosel=0;i<mclpo;i++)
      if (clm[i]) nosel++;

    if (rpos==mclpo+4) retv=1;
    if (rpos==mclpo+5) retv=2;
    if (rpos==mclpo+6) retv=3;

    if (((retv!=2)&&(nosel>2)&&(retv>0))||((retv==2)&&(nosel>0))) break;
	else retv=0;

    for(i=0;i<mclpo;i++) clm[i]=mask[i]=mask[i]*selmask[i];
    mask[mclpo+2]=fivefl;
    if (reffl)  strcpy(mnm[mclpo+3],"Refr");
    else  strcpy(mnm[mclpo+3],"Burs");
    mask[mclpo+3]=reffl;
    select_update(win,cx,cy,mask,mnm);
   
  }
for(i=0;i<cx*cy;i++) free(mnm[i]);
free(mnm);
close_window(win);
 *caltp=retv-1;
 *astyp=reffl;
}



find_some_correl(int polipo, int polix[], int poliy[])
{

  int i,j,k;
  int clid,clid1,clid2;
  char st[100];
  int nbin;
  int islen;
  int binln;
  int winx=mwinx,winy=mwiny;
  int eve,evewin,xx,yy,mkey;
  char ch;
  int msk[MAX_CL],smask[MAX_CL],dclno;
  int ind[MAX_CL],tclma[MAX_CL];
  int wxo,wyo;
  int redrfl;
  int hist[250],max,po,ncor;
  int *hisid,*hisi,*hisj;
  float *hisst,asy,ref,burst;
  int morepo;
  int nxdisp,nydisp;
  int ndisp;
  int wyd,wxd; 
  int ip,jp,idx;
  int caltyp,astyp,nall;

 nxdisp=10;
 nydisp=5;
 ndisp=nxdisp*nydisp;

 wxd=winx/nxdisp;
 wyd=winy/nydisp;
 for(i=0;i<clpo-1;i++) tclma[i]=0;

  smask[0]=0;msk[0]=0;
  for(i=1;i<clpo-1;i++) {smask[i]=1;msk[i]=clmask[i];}
  select_cl_for_correl(msk,smask,1,&caltyp,&astyp);


  
  for(i=1,dclno=0;i<clpo-1;i++)
    if (msk[i]){
      ind[dclno]=i+1;
      dclno++;
    }


  if (caltyp==0) nall=dclno*dclno;
  if (caltyp==2) nall=dclno;
  if (caltyp==1) nall=dclno*clpo;

  hisid=(int*)calloc(nall,sizeof(int));
  hisi=(int*)calloc(nall,sizeof(int));
 hisj=(int*)calloc(nall,sizeof(int));
  hisst=(float*)calloc(nall,sizeof(float));
  islen=50000;
  nbin=50;

  suwi=1;
 
 /* for(i=0;i<30;i++)
   printf("%i %f\n",hisst[i],hisid[i]);
 */



 binln=islen/smrate/nbin;
 
 
 if (caltyp==0)
   {
     for(i=po=0;i<dclno;i++)
       {

	 for(j=i+1;j<dclno;j++)
	   {
	     correl_calc(clust,respo,nbin,binln,hist,ind[i],ind[j],nodt,&max);
	     calc_assym(hist,nbin,&asy,&ref,&burst,0);


	     hisst[po]=(astyp)?(1.-ref):burst;
	     if ((!astyp)&&(ref>.2)) 
	         hisst[po]=0.;

	     hisid[po]=po;
	     hisi[po]=i;
	     hisj[po++]=j;
	   }
       }
     ncor=po;
   } 
 
 if (caltyp==1)
 {

  for(i=0;i<clpo-1;i++) tclma[i]=msk[i];

     for(i=po=0;i<dclno;i++)
       {
	 for(j=1;j<clpo;j++)
	   {
	     if (ind[i]==j+1) continue;
	     correl_calc(clust,respo,nbin,binln,hist,ind[i],j+1,nodt,&max);
	     calc_assym(hist,nbin,&asy,&ref,&burst,0);
	   
	     hisst[po]=(astyp)?(1.-ref):burst;
	     if ((!astyp)&&(ref>.2)) 
	       hisst[po]=0.;

	     hisid[po]=po;
	     hisi[po]=ind[i]-2;
	     hisj[po++]=j-1;
	   }

       }
     for(j=dclno=0;j<clpo-1;j++) ind[dclno++]=j+2;
     ncor=po;
   } 


if (caltyp==2)
 {
     for(i=po=0;i<dclno;i++)
       {

	 correl_calc(clust,respo,nbin,binln,hist,ind[i],ind[i],nodt,&max);
	 calc_assym(hist,nbin,&asy,&ref,&burst,1);
	 hisst[po]=(astyp)?(1.-ref):burst;
	 if ((astyp==0)&&(ref>.2)) 
	    hisst[po]=0.;
	 hisid[po]=po;
	 hisi[po]=i;
	 hisj[po++]=i;
       }
     ncor=po;
   } 



 sortd(ncor,hisst,hisid);

 
 morepo=0;

  sprintf(st,"Cross correlation of clusters");
  open_window(10,10,winx,winy,st,"Cross Corr",lac,lav,suwi);
  redrfl=0;
 while(1)
   {
     if ((redrfl)||((eve=next_event(&evewin))==EXPOSE))
	{

	  if ((!redrfl)&&(evewin==mawi))
	    {
	      show_points();
	      poliredraw(polipo,polix,poliy, HIC);
	    }

	  if ((redrfl)||(evewin==suwi))
	    {
	      clearwindow(suwi);
	      draw_some_corr_hist(suwi,ncor,nbin,binln,winx,winy,ind,hisid,hisi,hisj,morepo,hisst,nxdisp,nydisp,tclma);
	      redrfl=0;
	    }
	  
	      
	}

     else if (eve==CHCONF)
	{
	  if (evewin==mawi)
	  norm_points();
	  else if (evewin==suwi)
	    { 
	      
	      wxo=winx;wyo=winy;
	      getwinsize(&winx,&winy,suwi);

	     }

	}
     else if (eve==MOUPR)
       {
	 mousecoord(&xx,&yy,&mkey,suwi);
	 idx=yy/wyd*nxdisp+xx/wxd+morepo*ndisp;

	 if ((idx>=0)&&(idx<nall))
	   {
	     ip=hisi[hisid[idx]];
	     jp=hisj[hisid[idx]];


	     if ((ip>=0)&&(ip<clpo)&&(jp>=0)&&(jp<clpo))
	       {	 

		 tclma[ind[ip]-1]=1;
		 tclma[ind[jp]-1]=1;
		 redrfl=1;
	       }
	   }

       }
     
     else if(eve==KEYPR)
     {
	 getkey(&ch);

	 /*	 if (ch=='d')
	   {
	      saveprevcl();
	      delcl(0,suwi+1);
	      
	    

	       for(i=1,dclno=0;i<clpo-1;i++)
		 if (msk[i]){
		   ind[dclno]=i+1;
		   dclno++;
		 }

	   }
	 if (ch=='g')
	   {
	      saveprevcl();
	      mergecl(0,suwi+1);
	

	       for(i=1,dclno=0;i<clpo-1;i++)
		 if (msk[i]){
		   ind[dclno]=i+1;
		   dclno++;
		 }

	   }
	 if (ch=='t')
	   {
	     smask[0]=0;msk[0]=0;
	     for(i=1;i<clpo-1;i++) {smask[i]=1;msk[i]=clmask[i];}
	     select_cl(msk,smask,suwi+1);
	     for(i=1;i<clpo-1;i++) clmask[i]=msk[i];


	     for(i=1,dclno=0;i<clpo-1;i++)
	       if (msk[i]){
		 ind[dclno]=i+1;
		 dclno++;
	       }
	       }*/
	 if (ch=='u')
	   {
	      

	     undo_cl();
	    
	     redrfl=1;
	   }
	 if (ch=='n')
	   {
	     morepo++;
	     redrfl=1;
	   }

	 if (ch=='p')
	   {
	     if (morepo>0) morepo--;
	     redrfl=1;
	   }

	 if (ch=='q') 
	   {
	     for(i=0;i<clpo-1;i++) clmask[i]=tclma[i];
	     break;
	   }

          if (ch=='c') 
	   {
	     for(i=0;i<clpo-1;i++) tclma[i]=0;
	     redrfl=1;
	   }
	 if (ch=='Q') 
	   {
	     break;
	   }

     }     
   }

 free(hisst);
 free(hisid);
 free(hisi);
 free(hisj);
 close_window(suwi);

}




switch_cluster()
{
 int suwi,i;
 int newid[MAX_CL];
 int fromcl,tocl;
 suwi=1;
 fromcl=select_one_cl(suwi);
 tocl=select_one_cl(suwi);

 if (fromcl<tocl)
   {
     for(i=0;i<clpo;i++) newid[i]=i;

     for(i=fromcl;i<=tocl;i++)
       if (i!=fromcl)
	 newid[i]=i-1;
       else newid[i]=tocl;
   }else if (fromcl>tocl)
     {
       for(i=0;i<clpo;i++) newid[i]=i;
       
       for(i=tocl;i<=fromcl;i++)
	 if (i==fromcl) newid[i]=tocl;
       else newid[i]=i+1;
     }
 for(i=0;i<nodt;i++) clust[i]=newid[clust[i]];

}




switch_cluster1()
{
 int suwi,i;
 int newid[MAX_CL];
 int fromcl,tocl;
 suwi=1;
 fromcl=select_one_cl(suwi);
 tocl=select_one_cl(suwi);

 for(i=0;i<clpo;i++)
   if (i==fromcl) newid[i]=tocl;
   else if(i==tocl) newid[i]=fromcl;
 else newid[i]=i;

 for(i=0;i<nodt;i++) clust[i]=newid[clust[i]];

}

discrimclust(int ftno,int noft,int **fti,int *cli,int clwr,int clid[],int nproj,int ftiind[],int ftoind[]);




discrim_anal()
{

  int clma[MAX_CL],smask[MAX_CL],ind[MAX_CL];
  int i,j,k,mclpo;
  int nocldisc;
  int ftiidx[MAX_FT],ftoidx[MAX_FT];
  int ftino,ftono;

  
  mclpo=clpo-1;
  clma[0]=0;
  for(i=0;i<mclpo;i++)
    clma[i]=clmask[i];
  

  smask[0]=0;
  for(i=1;i<mclpo;i++) smask[i]=1;
  select_cl(clma,smask,1);  

  nocldisc=0;
  for(i=1;i<mclpo;i++)
    if (clma[i]){
      ind[nocldisc]=i+1;
      nocldisc++;
      }



  /* nocldisc=2;
  ind[0]=7;
  ind[1]=15;*/


  ftino=ftno-5-ftadd;  

  for(i=0;i<ftino;i++)
    ftiidx[i]=i;


  ftono=2;
  ftoidx[0]=ftno-2;ftoidx[1]=ftno-1;
  if (nocldisc>1)
    discrimclust(ftino,nodt,ftr,clust,nocldisc,ind,ftono,ftiidx,ftoidx);

}










int main(int argc, char *argv[])
{
  int i,j,k,eve,xx,yy,mkey;

  FILE *fpfet,*fpc,*fpstd;
  char ch,chbf[100];
  char clnm[100];
  char resnm[100],whl_nm[100];

  lac=argc;lav=argv;
  fpc=fopen(argv[1],"r");
  if (fpc==NULL)
    {
      printf("Error opening config file...\n");
      return(1);
    }

  if (fscanf(fpc,"%s",&chbf)!=1) 
    {
      printf("Error reading config file %s,\n",argv[1]);
      return(1);
    }

  fpfet=fopen(chbf,"r");
  if (fpfet==NULL)
    {
      printf("error opening file\n");
      return(1);
    }

  if (fscanf(fpc,"%s",&resnm)!=1) 
    {
      printf("Error reading config file %s \n",argv[1]);
      return(1);
    }

 if (fscanf(fpc,"%s",&clnm)!=1) 
    {
      printf("Error reading config file %s \n", argv[1]);
      return(1);
    }

 if (fscanf(fpc,"%s",&chbf)!=1) 
    {
      printf("Error reading config file %s \n", argv[1]);
      return(1);
    }

  fpseg=fopen(chbf,"rb");
  if (fpseg==NULL)
    {
      printf("error opening file\n");
      return(1);
    }

 if (fscanf(fpc,"%s",&chbf)!=1) 
    {
      printf("Error reading config file %s\n", argv[1]);
      return(1);
    }
  fpstd=fopen(chbf,"r");
  if (fpstd==NULL)
    {
      printf("error opening file\n");
      return(1);
    }

  if  (fscanf(fpc,"%i %i",&mwinx,&mwiny)!=2)
    { printf("Error reading screen coordinates\n");
      return(1); }


  if  (fscanf(fpc,"%i",&chno)!=1)
    { printf("Error reading channel number\n");
      return(1); }


  if  (fscanf(fpc,"%i",&slen)!=1)
    { printf("Error reading parameter\n");
      return(1); }


  if  (fscanf(fpc,"%i",&sbef)!=1)
    { printf("Error reading parameter\n");
      return(1); }


  if  (fscanf(fpc,"%i",&smrate)!=1)
    { printf("Error reading parameter\n");
      return(1); }

  if  (fscanf(fpc,"%i",&nbit)!=1)
    { printf("Error reading parameter\n");
      return(1); }

  if (nbit==12) nbit=2048; else nbit=0;

  if  (fscanf(fpc,"%i",&mul)!=1)
    { printf("Error reading parameter\n");
      return(1); }

  if (fscanf(fpc,"%s",&chbf)!=1) 
    {
      printf("Error reading config file %s\n",argv[1]);
      return(1);
    }

  //
  if (fscanf(fpc,"%i",&whl_fl)!=1) 
    {
      printf("Error reading config file %s\n",argv[1]);
      return(1);
    }

 if (whl_fl)
   {
     if (fscanf(fpc,"%s",&whl_nm)!=1) 
       {
	 printf("Error reading config file\n");
	 return(1);
       }
   }

 fscanf(fpfet,"%i",&ftno);
 rewind(fpfet);
 if (!strcmp(chbf,"no"))
   {
     normfl='n';
   }
 else {
   normfl='s';
   for(i=0;i<ftno;i++)
     if (fscanf(fpstd,"%f %f",&me1[i],&st1[i])<2) 
       {
	 printf("error reading std dev file at position %i\n",i);
	 return(1);
       }
 }
 me1[i]=me1[i+1]=st1[i]=st1[i+1]=0; /* extra features */
 
 load_clust(clnm);
 load_data(fpfet);
 load_res(resnm);
 
 allocateMemsone(); /* for clustassist */	
 
 
 if (whl_fl)
   load_whl(whl_nm);
 
 init_screen();
 setpalette();
 mawi=0;
 winsx=mwinx;winsy=mwiny;
 open_window(20,20,winsx,winsy,"Cluster Cutting","clustercut",argc,argv,mawi);
 selectcl(fpfet,clnm);
 
 
 close_window(mawi);
 close_screen();
 save_cl(clnm);
 return 0;
}
