#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <string.h>
// compile: gcc -Wall -g -o stcolmerge stcolmerge.c -lm


int getline1(FILE *fp,char st[])
{
  int i;
  i=0;
  if (feof(fp)) return -1;

  while((st[i++]=fgetc(fp))!='\n') if ((i>9999)||(feof(fp))) break;
  st[--i]=0;
  return i-1;

}
int main(int argc,char *argv[])
{
 char st[10000];
 int i;
 FILE *fp,*fp1,*fp2;

 if (!strcmp(argv[1],"-")) fp1=stdin;
 else fp1=fopen(argv[1],"r");

  if (fp1==NULL)
    {
      printf("error opening config file\n");
      exit(1);
    }
 
  if (!strcmp(argv[2],"-")) fp2=stdin;
  else fp2=fopen(argv[2],"r");

  if (fp2==NULL)
    {
      printf("error opening config file\n");
      exit(1);
    }

  if (!strcmp(argv[3],"-")) fp=stdout;
  else fp=fopen(argv[3],"w");
  if (fp==NULL)
    {
      printf("error opening config file\n");
      exit(1);
    }

  while(1)
    {
      if ((i=getline1(fp1,st))==-1) break;
      fprintf(fp,"%s ",st);
      if ((i=getline1(fp2,st))==-1) break;
      fprintf(fp,"%s\n",st);
    } 
  return 0;
}
