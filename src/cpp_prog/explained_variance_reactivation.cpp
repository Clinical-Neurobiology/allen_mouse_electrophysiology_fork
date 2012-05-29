/**************************************************************
Purpose: - program to calculated the explained variance (EV)
                 and test if it is significantly larger than 
                 reverse explained variance (EVrev)

                 that is done like described in Hoffman and McNaughton 2002 Science

Arguments: 3_col_file
Author:Kevin Allen
Date:13.11.2010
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
  string prog_name=argv[0];
  int num_arg_needed=1;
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
      cerr << '\n';
      cerr << prog_name << ", " << PACKAGE_NAME << ": " << PACKAGE_VERSION << "\n" << PACKAGE_COPYRIGHT << "\n\n";
      cerr << "Usage for " << prog_name << " is \n";
      cerr << prog_name<< " 3_column_file\n";
      cerr <<"Here is an example: "<< prog_name << " file_1" << '\n';
      cerr << "The program calculates the Explained Variance for reactivation analysis, see Hoffman and McNaugthon 2002, Science\n";
      cerr << "The input file should have the instantaneous firing rate correlation for all pairs of cells\n";
      cerr << "First column is exploratory, second column is pre-exploratory, third column is post-exploratory \n";
      cerr << "output: EV_exp_post_minus_pre EV_exp_pre_minus_post diff_EV probability low_interval high_interval\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }
  // variables for file names
  string file_name= argv[optind];
  int file_lines;
  double* exp;
  double* pre;
  double* post;
  
  double EV_exp_post_minus_pre;
  double EV_exp_pre_minus_post;
  double diff_EV; // diff between the 2 EVs,
 
 double invalid = 9999999;


 int number_shufflings=10000;
 int random_index;
 double* diff_EV_shuffling;
 double* exp_sh;
 double* pre_sh;
 double* post_sh;  
 double EV_exp_post_minus_pre_sh;
 double EV_exp_pre_minus_post_sh;
 double probability;
 double interval_probability=0.95;
 double low_interval;
 double high_interval;
 if(! file_length(prog_name,file_name, file_lines))
    {
      return 1;
    }
  exp = new double [file_lines];
  pre = new double [file_lines];
  post = new double [file_lines];
  if(! read_three_columns_file(prog_name,file_name,exp,pre,post,file_lines))
    {
      delete[] exp;
      delete[] pre;
      delete[] post;
      return 1;
    }
  
  EV_exp_post_minus_pre=pow(partial_correlation (prog_name,exp,post,pre,file_lines,invalid),2);
  EV_exp_pre_minus_post=pow(partial_correlation (prog_name,exp,pre,post,file_lines,invalid),2);
  diff_EV=EV_exp_post_minus_pre-EV_exp_pre_minus_post;
  
  // do the shuffling
  diff_EV_shuffling= new double [number_shufflings];
  exp_sh=new double[file_lines];
  pre_sh=new double[file_lines];
  post_sh=new double[file_lines];
  srand((unsigned)time(0)); // set the seed
  for (int i = 0; i < number_shufflings; i++)
    {
      // select the triplets randomly from the observed triplets
      for (int j = 0; j < file_lines;j++)
	{
	  // get a random number from 0 to file_lines;
	  random_index=rand()%file_lines;
	  exp_sh[j]=exp[random_index];
	  pre_sh[j]=pre[random_index];
	  post_sh[j]=post[random_index];
	}
      // calculate the diff_EV
      EV_exp_post_minus_pre_sh=pow(partial_correlation (prog_name,exp_sh,post_sh,pre_sh,file_lines,invalid),2);
      EV_exp_pre_minus_post_sh=pow(partial_correlation (prog_name,exp_sh,pre_sh,post_sh,file_lines,invalid),2);
      diff_EV_shuffling[i]=EV_exp_post_minus_pre_sh-EV_exp_pre_minus_post_sh;
    }
  
  // if reactivation, diff_EV is larger than 0. Find the probability of being 0 or smaller in the shuffling distribution of diff_EV
  probability=probability_of_being_equal_or_smaller(diff_EV_shuffling,
						    number_shufflings,
						    0.0);
  
  confidence_intervals(diff_EV_shuffling,number_shufflings,interval_probability, 0.00001, low_interval, high_interval);
  printf("%lf %lf %lf %lf %lf %lf\n",EV_exp_post_minus_pre*100, EV_exp_pre_minus_post*100,diff_EV*100,probability,low_interval*100,high_interval*100);
  

 delete[] diff_EV_shuffling;
 delete[] exp_sh;
 delete[] pre_sh;
 delete[] post_sh;
 delete[] exp;
 delete[] pre;
 delete[] post;
 return 0;
}


