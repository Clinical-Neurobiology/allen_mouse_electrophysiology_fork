/****************************************************************************
Copyright (C) 2010 Kevin Allen
speed_intervals
Purpose: join intervals using different logics
         
Arguments :        interval_1_file

Option: -o
Compile:g++ -Wall -g -o join_intervals_one_file join_intervals_one_file.cpp ../../lib/libelectro.a
Author:Kevin Allen
Date:12.10.2009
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
  bool with_o_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=1;
  int non_opt_arguments; // given by the user
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "o")) != -1)
    {
      switch (opt)
	{
	case  'o':
	  {
	    with_o_opt=true;
	    break;
	  }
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
      cerr << argv[0] << " takes 1 arguments\n" 
	   <<"interval_file\n";
      cerr << "here is an example\n";
      cerr << argv[0] << " file1" << '\n';
      cerr << "interval file is 2 integers per line with a space in between\n";
      cerr << "opt o: join the overlapping or adjacent intervals\n"; 
      cerr << "you gave " << non_opt_arguments << " arguments\n";
      return (1);
    }
  
  string file_name = argv[optind];
  int file_lines;
  int* start;
  int* end;
  
  // read one file 
  if(! file_length(prog_name,file_name,file_lines))
    {
      return 1;
    }
  start = new int[file_lines];
  end = new int[file_lines];
  if(! read_two_columns_file(prog_name, file_name, start, end, file_lines))
    {
      delete[] start;
      delete[] end;
      return 1;
    }
  // join the overlapping and adjacent intervals
  if (with_o_opt)
    {
      join_overlapping_and_adjacent_intervals(prog_name,
					      start,
					      end,
					      file_lines);
      for (int i = 0; i < file_lines; i++)
	{
	  cout << start[i] << " " << end[i] << '\n';
	}
    }
  delete[] start;
  delete[] end;
  return (0);
}
