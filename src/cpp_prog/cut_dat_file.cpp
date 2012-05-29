/****************************************************************************
Program to cut out a part of a dat file and save it into a different file

Arguments :	1) original file name
	    	2) output file name
		3) number of channels
                4) number_samples

Compile: g++ -Wall -g -o cut_dat_file cut_dat_file.cpp read_data_file.cpp ../../lib/libelectro.a
****************************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <iostream>
#include <math.h>
#include <unistd.h> // gnu c library
#include "libelectro.h"
#include "../../config.h"
using namespace std;

/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
 char* prog_name = argv[0];
  if (argc !=  6)
    {
      cerr << '\n';
      cerr << prog_name << ", " << PACKAGE_NAME << ": " << PACKAGE_VERSION << "\n" << PACKAGE_COPYRIGHT << "\n\n";
      cerr 	<< prog_name << " takes 5 args" 
		<<" (prog_name file_name new_file_name num_channels start_sample end_sample)" << '\n';
      cerr << "Here is an example: prog_name jc24-1404-0405.dat jc24-1404-0405.dat1 64 0 20000" << '\n';
      cerr << "what was given\n" ;
      for (int i = 0; i < argc; i++)
	{
	  cerr << "argv " << i << ":" <<  argv[i] << '\n';
	}
      return (1);
    }
 int num_channels; // number of channels in file
 long int start_index;
 long int end_index;

 char* file_name = argv[1];
 char* new_file_name = argv[2];
 sscanf(argv[3],"%d",&num_channels);
 sscanf(argv[4],"%ld",&start_index);
 sscanf(argv[5],"%ld",&end_index);
 ///////////////////////////////////////////////////////////////
 // do some check for arguments
 if ( start_index < 0)
   {
     
cerr << prog_name << ": start index is smaller than 0\n";
     cerr << "start index : " << start_index << '\n';
     return 1;
   }
 if (end_index <=start_index)
   {
     cerr << prog_name << ": end_index <= start index\n";
     return 1;
   }
 if ( file_name == new_file_name )
   {
     cerr << prog_name  << ": the output file name is the same of the original file name\n";
     return 1; 
   }
 ////////////////////////////////////////////////////////////////
 // object to read the data and write 
 struct data_file_si df; // create the structure for file
 if(init_data_file_si(&df,file_name,num_channels)!=0) // initialize
    {
      cerr << prog_name << ": problem initialisation of file " << file_name << '\n';
      return 1;
    }
 if(data_file_si_cut_data_file(&df,new_file_name,start_index, end_index)!=0)
   {
     cerr << prog_name << ": problem saving the new file " << new_file_name << '\n';
     return 1;
   }
 clean_data_file_si(&df);
 return 0; 
}
