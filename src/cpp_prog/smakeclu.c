//g++ -Wall -g -o smakeclu smakeclu.c
#include<stdio.h>
#include<math.h>
int main(int argc, char *argv[])
{
 FILE *fp;
 int no,i;
 fp=fopen(argv[1],"w");
 if (fp==NULL)
   {
     printf("File opening error\n");
     return(1);
   }
 if ((sscanf(argv[2],"%i",&no)!=1)||(no<1))
   {
     printf("Not proper paramter\n");
     return (1);
   }
 no=no+1;
 for(i=0;i<no;i++)
   fprintf(fp,"1\n");
 fclose(fp);
 return 0;
}
