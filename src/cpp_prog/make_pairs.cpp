/**************************************************************
Copyright (C) 2010 Kevin Allen
make_pairs.cpp
Purpose: print the pairs of cells
Arguments: cell_list1 [-f <cell_list2>]
Compile:g++ -Wall -g -o make_pairs make_pairs.cpp ../../lib/libelectro.a
std::cout  cell_id1 cell_id2
Author:Kevin Allen
Date:07.09.2010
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
  // parce the arguments from the command line
  int num_arg_needed=1; // required
  int non_opt_arguments; // given by the user
  string prog_name=argv[0];
  bool with_f_opt=false; // flag
  bool with_b_opt=false;
  string cell_file_name_2;
  int opt; // to get the option
  // gnu getopt function to get the options 
  while ((opt=getopt(argc, argv, "f:b")) != -1)
    {
      switch (opt)
	{
	case  'f':
	  {
	    with_f_opt=true;
	    cell_file_name_2=optarg;
	    break;
	  }
	case 'b':
	  {
	    with_b_opt=true;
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
      cerr << prog_name
	   << " [-f <file_cell_list_2>] file_cell_list_1\n";
      cerr <<"option -f, then give a second list of cells, the pairs will be made across files\n";
      cerr <<"option -b, print reverse pairs also (1-2 and also 2-1)\n";
      cerr << "output: clu1 clu2\n";
      cerr << "number of pairs equals to num_cells*(num_cells-1)/2\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
	return (1);
    }

  // get the required, non-option arguments
  string cell_file_name_1 = argv[optind];
  // to get data form the files
  int* cell_1;
  int* cell_2=NULL;
  int* p_1;
  int* p_2;
  int cell_lines_1=0;
  int cell_lines_2=0;
  int num_pairs=0;
  // read first file
  if(! file_length(prog_name,cell_file_name_1, cell_lines_1))
    {
      return 1;
    }
  cell_1 = new int [cell_lines_1];
  if(! read_one_column_file(prog_name, cell_file_name_1, cell_1, cell_lines_1))
    {
      delete[] cell_1;
      return 1;
   }
  if (with_f_opt)
    {
      // read second file
      if(! file_length(prog_name,cell_file_name_2, cell_lines_2))
	{
	  delete[] cell_1;
	  return 1;
	}
      cell_2 = new int [cell_lines_2];
      if(! read_one_column_file(prog_name, cell_file_name_2,cell_2,cell_lines_2))
	{
	  delete[] cell_1;
	  delete[] cell_2;
	  return 1;
	}
    } 
  if (with_f_opt==false)
    {
      num_pairs=num_possible_pairs(cell_lines_1);
      p_1= new int [num_pairs];
      p_2= new int [num_pairs];
      make_pairs(cell_lines_1, cell_1, p_1, p_2);
    }
  if (with_f_opt)
    {
     num_pairs=num_possible_pairs(cell_lines_1,cell_lines_2, cell_1,cell_2);
      p_1= new int [num_pairs];
      p_2= new int [num_pairs];
      make_pairs(cell_lines_1,cell_lines_2, cell_1,cell_2,p_1,p_2);
    }
  for (int i = 0 ; i < num_pairs; i++)
    {
      cout << p_1[i] << " " << p_2[i] << '\n';
    }
  if(with_b_opt)
    {
      for (int i = 0 ; i < num_pairs; i++)
	{
	  cout << p_2[i] << " " << p_1[i] << '\n';
	}
    }
  delete[] cell_1;
  if(with_f_opt)
    {
      delete[] cell_2;
    }
  delete[] p_1;
  delete[] p_2;
}
