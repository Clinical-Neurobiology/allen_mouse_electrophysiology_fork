/**************************************************************
average_map
Purpose: - create the average map from many maps that are in a single file 
         - print x y mean se
      
Arguments: file_with_maps [-v <invalid_value>]
Compile:g++ -Wall -g -o average_map average_map.cpp ../../lib/libelectro.a
Author:Kevin Allen
Date:11.11.2009
***************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <assert.h>
#include <math.h>
#include <unistd.h> // gnu c library
#include "libelectro.h"
#include "../../config.h"
using namespace std;
/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  bool with_v_opt=false;
  bool with_m_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=1;
  int non_opt_arguments; // given by the user
  double invalid_value=-1;
  int min_valid=1;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "v:m:")) != -1)
    {
      switch (opt)
	{
	case  'v':
	  {
	    with_v_opt=true;
	    invalid_value=atof(optarg);
	    break;
	  }
	case  'm':
	  {
	    with_m_opt=true;
	    min_valid=atoi(optarg);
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
      cerr << '\n';
      cerr << prog_name << ", " << PACKAGE_NAME << ": " << PACKAGE_VERSION << "\n" << PACKAGE_COPYRIGHT << "\n\n";
      cerr << "Usage for " << prog_name << " is \n";
      cerr << prog_name<< " file_with_map [-v <invalid_value>\n";
      cerr <<"Here is an example: "<< prog_name << " all_map -v -1" << '\n';
      cerr << '\n';
      cerr <<"option -v, then give the value that means invalid data point\n";
      cerr <<"option -m, then give the minimum number of valid values per bin to output valid value\n";
      cerr <<"input can be x y fr or clu x y fr\n";
      cerr <<"output x y mean se\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }
  // variables for file names
  string map_file_name;
  map_file_name = argv[optind];
  // pointers to array for the data of the files
  int file_num_col;
  int* x;
  int* y;
  double* fr; // values
  string* left_over_column;
  double* one_bin_data;
  int max_x;
  int max_y;
  int map_lines;
  int num_data_one_bin;


  /////////////////////////////////////////////
  //////////////// read the map file//////////
  /////////////////////////////////////////////
  if(! file_length(prog_name,map_file_name, map_lines))
    {
      cerr << prog_name << ": problem getting file length of " << map_file_name << '\n';
      return 1;
    }
  if (! file_num_columns(prog_name,map_file_name,file_num_col))
    {   
      cerr << prog_name << ": problem getting columns of " << map_file_name << '\n';
      return 1;
    }
  
  if (file_num_col!=3&&file_num_col!=4)
    {
      cerr << prog_name 
	   << " need cycle files with 3 or 4columns, not " 
	   << file_num_col << '\n';
      return 1;
    }
  
  x = new int [map_lines];
  y = new int [map_lines];
  fr = new double [map_lines];
  left_over_column = new string [map_lines];
  one_bin_data = new double [map_lines];

  if (file_num_col==3)
    {
      if(! read_three_columns_file(prog_name, map_file_name, x,y,fr,map_lines))
	{
	  delete[] x;
	  delete[] y;
	  delete[] fr;
	  delete[] left_over_column;
	  delete[] one_bin_data;
	  return 1;
	}
    }
  if (file_num_col==4)
    {
      if(! read_four_columns_file(prog_name,map_file_name,left_over_column,x,y,fr,map_lines))
	{
	  delete[] x;
	  delete[] y;
	  delete[] fr;
	  delete[] left_over_column;
	  delete[] one_bin_data;
	  return 1;
	}
    }
  max_x=find_max(map_lines,x);
  max_y=find_max(map_lines,y);
  for (int i = 0; i < max_x; i++)
    {
      for (int j = 0; j < max_y; j++)
	{
	  num_data_one_bin=0;
	  for (int k = 0; k < map_lines; k++)
	    {
	      if (x[k]==i&&y[k]==j&&fr[k]!=invalid_value)
		{
		  one_bin_data[num_data_one_bin]=fr[k];
		  num_data_one_bin++;
		}
	    }
	  // get the mean and se for that bin
	  if (num_data_one_bin>min_valid)
	    {	    
	      cout << i 
		   << " " 
		   << j 
		   << " "
		   << mean(num_data_one_bin,one_bin_data,invalid_value) << " " 
		   << standard_deviation(num_data_one_bin,one_bin_data,invalid_value)/sqrt(num_data_one_bin) << '\n';
	    }
	  else
	    {
	      cout << i 
		   << " " 
		   << j 
		   << " "
		   << invalid_value 
		   << " " 
		   << invalid_value << '\n';
	    }
	}
    }
  delete[] x;
  delete[] y;
  delete[] fr;
  delete[] left_over_column;
  delete[] one_bin_data;
  return 0;
}
