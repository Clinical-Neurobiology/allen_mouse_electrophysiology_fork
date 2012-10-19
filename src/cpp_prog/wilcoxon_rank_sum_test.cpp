/**************************************************************
wilcoxon_rank_sum_test.cpp
Purpose: - do a wilcoxon's rank-sum test on two independent samples
         - print w w_prime n1 n2 p_one-tailed p_two-tailed
         - unless you have a-priori reason to expect a given difference, use
           p_two-tailed value to test significance
         - you can find all info in 
           Howell's "Statistical Methodes for Psychology", page 647
Arguments: file_1 file_2 [-v <invalid>
Compile:g++ -Wall -g -o wilcoxon_rank_sum_test wilcoxon_rank_sum_test.cpp ../../lib/libelectro.a
Author:Kevin Allen
Date:11.01.2010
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
  int num_arg_needed=2;
  int non_opt_arguments; // given by the user
  double invalid_value=-1;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "v:m")) != -1)
    {
      switch (opt)
	{
	case  'v':
	  {
	    with_v_opt=true;
	    invalid_value=atof(optarg);
	    break;
	  }
	case 'm':
	  {
	    with_m_opt=true;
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
      cerr << prog_name<< " file_1 file_2 [-v <invalid_value>\n";
      cerr <<"Here is an example: "<< prog_name << " file_1 file_2 -v -1" << '\n';
      cerr << '\n';
      cerr << "This will do rank-sum test for independent samples\n";
      cerr << "A bug was observed in the program, you should use R instead\n";
      cerr <<"option -v, then give the value that means invalid data point, by default this is -1\n";
      cerr <<"option -m, then will do a Wilcoxon Matched-Pairs Signed-Ranks Test\n";
      cerr <<"output:w w_prime n_1 n_2 p_one_tailed p_two_tailed\n";
      cerr <<"based on Howell page 647\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }
  cerr << "A bug was observed in " << prog_name << ", you should use R instead\n";
  // variables for file names
  string file_1_name;
  string file_2_name;
  file_1_name = argv[optind];
  file_2_name = argv[optind+1];
  int file_1_lines;
  int file_2_lines;
  double* data_1;
  double* data_2;
  int num_col;
  
  // for results
  double w = -1;
  double w_prime = -1;
  int n_1 = -1;
  int n_2 = -1;
  double p_one_tailed = -1;
  double p_two_tailed = -1;

  /////////////////////////////////////////////
  //////////////// read the two files//////////
  /////////////////////////////////////////////
  if(! file_length(prog_name,file_1_name, file_1_lines))
    {
      return 1;
    }
  if (! file_num_columns(prog_name,file_1_name, num_col))
    {   
      return 1;
    }
  
  if (num_col!=1)
    {
      cerr << prog_name 
	   << " need files with 1 column, not " 
	   << num_col << " columns" << '\n';
      return 1;
    }
  data_1 = new double [file_1_lines];
  if(! read_one_column_file(prog_name,file_1_name,data_1,file_1_lines))
    {
      delete[] data_1;
      return 1;
    }
  /// read file 2
  if(! file_length(prog_name,file_2_name,file_2_lines))
    {
      return 1;
    }
  if (! file_num_columns(prog_name,file_2_name, num_col))
    {   
      return 1;
    }
  if (num_col!=1)
    {
      cerr << prog_name 
	   << " need files with 1 column, not " 
	   << num_col << " columns" << '\n';
      delete[] data_1;
      return 1;
    }
  data_2 = new double [file_2_lines];
  if(! read_one_column_file(prog_name,file_2_name,data_2,file_2_lines))
    {
      delete[] data_1;
      delete[] data_2;
      return 1;
    }


  if(with_m_opt)
    { 
      // for matched-pairs
      wilcoxon_matched_pairs_signed_rank_test(prog_name,
			     data_1,
			     file_1_lines,
			     data_2,
			     file_2_lines,
			     invalid_value,
			     w, // w value of test
			     w_prime,
			     n_1, // n without invalid data
			     n_2, // 
			     p_one_tailed,
			     p_two_tailed);
    }
  else
    {// for independent observations
      wilcoxon_rank_sum_test(prog_name,
			     data_1,
			     file_1_lines,
			     data_2,
			     file_2_lines,
			     invalid_value,
			     w, // w value of test
			     w_prime,
			     n_1, // n without invalid data
			     n_2, // 
			     p_one_tailed,
			     p_two_tailed);
    }
  // print the results
  cout << w << " " 
       << w_prime << " " 
       << n_1 << " " 
       << n_2 << " " 
       << p_one_tailed << " " 
       << p_two_tailed << '\n';

  // delete memory
  delete[] data_1;
  delete[] data_2;
  return 0;
}
