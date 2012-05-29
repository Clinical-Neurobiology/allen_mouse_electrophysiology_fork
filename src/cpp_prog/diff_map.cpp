/**************************************************************
diff_map
Purpose: - print the significance level of difference between two sets of maps 
         - print x y diff p
Arguments: file_1 file_2 [-v <invalid_value>]
Compile:g++ -Wall -g -o diff_map diff_map.cpp ../../lib/libelectro.a
Author:Kevin Allen
Date:13.01.2010
***************************************************************/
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
  bool with_s_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=2;
  int non_opt_arguments; // given by the user
  double invalid=-1;
  double sign_level=0.05;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "v:s:")) != -1)
    {
      switch (opt)
	{
	case  'v':
	  {
	    with_v_opt=true;
	    invalid=atof(optarg);
	    break;
	  }
	case  's':
	  {
	    with_s_opt=true;
	    sign_level=atof(optarg);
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
      cerr << prog_name<< " file_1 file_2 [-v <invalid>\n";
      cerr <<"Here is an example: "<< prog_name << " file_1 file_2 -v -1" << '\n';
      cerr << '\n';
      cerr <<"option -v, then give the value that means invalid data point\n";
      cerr <<"option -s, then give the significance level\n";
      cerr <<"the file should have id x y fr format\n";
      cerr << "x y mean_1 mean_2 se_1 se_2 num_values_1 num_values_2 diff p_smaller p_larger\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }
  // variables for file names
  string file_name_1;
  string file_name_2;
  file_name_1 = argv[optind];
  file_name_2 = argv[optind+1];
  
  // pointers to array for the data of the files
  int file_num_col_1;
  int file_num_col_2;
  int* x_1;
  int* x_2;
  int* y_1;
  int* y_2;
  double* fr_1; // values
  double* fr_2;
  string* id_1;
  string* id_2;
  int file_1_lines;
  int file_2_lines;
 

  int max_x_1;
  int max_x_2;
  int max_y_1;
  int max_y_2;
  int max_x;
  int max_y;
  int num_values_1;
  int num_values_2;
  double* values_one_bin_1;
  double* values_one_bin_2;
  double mean_1;
  double mean_2;
  double se_1;
  double se_2;
  double diff;
  int num_shuffles = 1000;

  int total_n;
  double* all_fr; // for shuffling the fr across group
  double* all_diff;
  double mean_shuf_1;
  double mean_shuf_2;
  double p_smaller;
  double p_larger;
  /////////////////////////////////////////////
  //////////////// read the fisrt file////////
  /////////////////////////////////////////////
  if(!file_length(prog_name,file_name_1,file_1_lines))
    {
      return 1;
    }
  if (! file_num_columns(prog_name,file_name_1,file_num_col_1))
    {   
      return 1;
    }
  
  if (file_num_col_1!=3&&file_num_col_1!=4)
    {
      cerr << prog_name
	   << " need files with 3 or 4 columns, not " 
	   << file_num_col_1 << '\n';
      return 1;
    }
  x_1 = new int [file_1_lines];
  y_1 = new int [file_1_lines];
  fr_1 = new double [file_1_lines];
  id_1 = new string [file_1_lines];
  if (file_num_col_1==3)
    {
      if(! read_three_columns_file(prog_name,file_name_1, x_1,y_1,fr_1,file_1_lines))
	{
	  delete[] x_1;
	  delete[] y_1;
	  delete[] fr_1;
	  delete[] id_1;
	  return 1;
	}
    }
  if (file_num_col_1==4)
    {
      if(! read_four_columns_file(prog_name,file_name_1,id_1,x_1,y_1,fr_1,file_1_lines))
	{
	  delete[] x_1;
	  delete[] y_1;
	  delete[] fr_1;
	  delete[] id_1;
	  return 1;
	}
    }


  /////////////////////////////////////////////
  //////////////// read the second file////////
  /////////////////////////////////////////////
  if(! file_length(prog_name,file_name_2,file_2_lines))
    {
      delete[] x_1;
      delete[] y_1;
      delete[] fr_1;
      delete[] id_1;
      return 1;
    }
  if (! file_num_columns(prog_name,file_name_2,file_num_col_2))
    {   
      delete[] x_1;
      delete[] y_1;
      delete[] fr_1;
      delete[] id_1;
      return 1;
    }
  
  if (file_num_col_2!=3&&file_num_col_2!=4)
    {
      cerr << prog_name
	   << " need files with 3 or 4 columns, not " 
	   << file_num_col_2 << '\n';
      delete[] x_1;
      delete[] y_1;
      delete[] fr_1;
      delete[] id_1;
      return 1;
    }
  x_2 = new int [file_2_lines];
  y_2 = new int [file_2_lines];
  fr_2 = new double [file_2_lines];
  id_2 = new string [file_2_lines];
  if (file_num_col_2==3)
    {
      if(! read_three_columns_file(prog_name,file_name_2, x_2,y_2,fr_2,file_2_lines))
	{
	  delete[] x_1;
	  delete[] y_1;
	  delete[] fr_1;
	  delete[] id_1;
	  delete[] x_2;
	  delete[] y_2;
	  delete[] fr_2;
	  delete[] id_2;
	  return 1;
	}
    }
  if (file_num_col_2==4)
    {
      if(! read_four_columns_file(prog_name,file_name_2,id_2,x_2,y_2,fr_2,file_2_lines))
	{
	  delete[] x_1;
	  delete[] y_1;
	  delete[] fr_1;
	  delete[] id_1;
	  delete[] x_2;
	  delete[] y_2;
	  delete[] fr_2;
	  delete[] id_2;
	  return 1;
	}
    }

  // the data have been read successfully
  // now find the mean difference at each bin and do some shuffling
  
  
  // size of the maps
  max_x_1=find_max(file_1_lines,x_1);
  max_x_2=find_max(file_2_lines,x_2);
  max_y_1=find_max(file_1_lines,y_1);
  max_y_2=find_max(file_2_lines,y_2);
  if(max_x_1>max_x_2)
    {
      max_x=max_x_1;
    }
  else
    {
      max_x=max_x_2;
    }
  if(max_y_1>max_y_2)
    {
      max_y=max_y_1;
    }
  else
    {
      max_y=max_y_2;
    }
  
  values_one_bin_1 = new double[file_1_lines];
  values_one_bin_2 = new double[file_2_lines];
  all_fr = new double [file_1_lines+file_2_lines];// max possible size needed
  all_diff = new double [num_shuffles];
  for (int x = 0; x < max_x; x++)
    {
      for (int y = 0; y < max_y; y++)
	{
	   num_values_1=0;
	   num_values_2=0;
	   for (int k = 0; k < file_1_lines;k++)
	     {
	       if (x_1[k]==x&&y_1[k]==y&&fr_1[k]!=invalid)
		 {
		   values_one_bin_1[num_values_1]=fr_1[k];
		   num_values_1++;
		 }
	     }
	   for (int k = 0; k < file_2_lines;k++)
	     {
	       if (x_2[k]==x&&y_2[k]==y&&fr_2[k]!=invalid)
		 {
		   values_one_bin_2[num_values_2]=fr_2[k];
		   num_values_2++;
		 }
	     }
	   mean_1=mean(num_values_1,values_one_bin_1);
	   mean_2=mean(num_values_2,values_one_bin_2);
	   se_1=standard_deviation(num_values_1,values_one_bin_1)/sqrt(num_values_1);
	   se_2=standard_deviation(num_values_2,values_one_bin_2)/sqrt(num_values_2);
	   total_n=num_values_1+num_values_2;
	   diff=mean_1-mean_2;
	   for (int i = 0; i < num_shuffles; i++)
	     {
	       // put all fr from both groups into one vector
	       for (int j = 0 ; j < num_values_1;j++)
		 {
		   all_fr[j]=values_one_bin_1[j];
		 }
	       for (int j = 0; j < num_values_2;j++)
		 {
		   all_fr[j+num_values_1]=values_one_bin_2[j];
		 }
	       // shuffle the fr in that vector
	       shuffle_vector(all_fr,total_n);
	       
	       // seperate the values into 2 groups
	       for (int j = 0 ; j < num_values_1;j++)
		 {
		   values_one_bin_1[j]=all_fr[j];
		 }
	       for (int j = 0; j < num_values_2;j++)
		 {
		   values_one_bin_2[j]=all_fr[j+num_values_1];
		 }
	       
	       mean_shuf_1=mean(num_values_1,values_one_bin_1);
	       mean_shuf_2=mean(num_values_2,values_one_bin_2);
	       all_diff[i]=mean_shuf_1-mean_shuf_2;
	     }
	   p_smaller=probability_of_being_equal_or_smaller(all_diff,
							  num_shuffles,
							  diff);
	   p_larger=probability_of_being_equal_or_larger(all_diff,
							 num_shuffles,
							 diff);




	   cout << x << " " << y << " " 
		<< mean_1 << " " << mean_2 << " "
		<< se_1 << " " << se_2 << " "
		<< num_values_1 << " " << num_values_2 << " "
		<< diff << " " 
		<< p_smaller << " "
		<< p_larger ;

	   if (p_smaller<sign_level || p_larger < sign_level)
	     {
	       cout << " *\n";
	     }
	   else
	     {
	       cout << '\n';
	     }
	}
    }
  
  delete[] x_1;
  delete[] y_1;
  delete[] fr_1;
  delete[] id_1;
  delete[] x_2;
  delete[] y_2;
  delete[] fr_2;
  delete[] id_2;
  delete[] values_one_bin_1;
  delete[] values_one_bin_2;
  delete[] all_fr;
  delete[] all_diff;
  return 0;
}
