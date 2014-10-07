/****************************************************************************
Copyright (C) 2014 Kevin Allen
speed.cpp
Purpose: print the ifr within some epochs
         for examples immobility epochs

Author:Kevin Allen
Date:01.08.2014
****************************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <assert.h>
#include <math.h>
#include <unistd.h>
#include "libelectro.h"
#include "../../config.h"
using namespace std;

/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  string prog_name=argv[0];
  int num_arg_needed=2;
  int non_opt_arguments; // given by the user
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "")) != -1)
    {
      switch (opt)
	{
	default : 
	  {
	    return 1;
	  }
	}
    }
  non_opt_arguments=argc-optind; // number of non-option argument required
  if ((non_opt_arguments) !=  num_arg_needed)
    {
      cerr << prog_name << ", " << PACKAGE_NAME << ": " << PACKAGE_VERSION << "\n" << PACKAGE_COPYRIGHT << "\n\n";
      cerr << prog_name << ", prints ifr within epochs\n";
      cerr 	<< prog_name << " takes 2 arguments\n" 
		<<"ifr_file epochs_file\n" ;
      cerr << "example:" << prog_name << " ifr_in_epochs ka19990-0200202.ifr.2 immobiligy_epochs" << "\n\n";
      cerr << "you gave: \n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << i << " " << argv[i] << '\n';
	}
      return (1);
    }
  string ifr_file_name;
  string epoch_file_name;
  int ifr_lines;
  int epoch_lines;

  string* epoch_code;
  int* epoch_start=NULL;
  int* epoch_end=NULL;
  int* res;
  double* ifr=NULL;

  
  // read arguments
  ifr_file_name =  argv[optind];
  epoch_file_name =  argv[optind+1];


  // read ifr file 
 if(! file_length(prog_name,ifr_file_name,ifr_lines))
   {
     return 1;
   }
 ifr = new double[ifr_lines];
 res = new int[ifr_lines];
 if(! read_two_columns_file(prog_name,ifr_file_name,res, ifr, ifr_lines))
   {
     delete[] ifr;
     delete[] res;
     return 1;
   }

  // read ifr file 
 if(! file_length(prog_name,epoch_file_name,epoch_lines))
   {
     return 1;
   }
 epoch_code = new string[epoch_lines];
 epoch_start = new int[epoch_lines];
 epoch_end = new int[epoch_lines];
 if(! read_three_columns_file(prog_name,epoch_file_name,epoch_code, epoch_start,epoch_end, epoch_lines))
   {
     delete[] ifr;
     delete[] res;
     delete[] epoch_code;
     delete[] epoch_start;
     delete[] epoch_end;
     return 1;
   }

 int within_ifr_res;
 int res_diff=res[1]-res[0];
 for(int i = 0; i < epoch_lines;i++)
   {
     within_ifr_res=0;
     for(int j = 0; j < ifr_lines;j++)
       {
	 if(res[j]>epoch_start[i]&& res[j]<=epoch_end[i])
	   {
	     cout << i << " " << epoch_code[i] << " " << res[j] << " " << within_ifr_res << " " << ifr[j] << '\n';
	     within_ifr_res=within_ifr_res+res_diff;
	   }
	 
       }
   }

 







 delete[] ifr;
 delete[] res;
 delete[] epoch_code;
 delete[] epoch_start;
 delete[] epoch_end;
 return (0);
}
