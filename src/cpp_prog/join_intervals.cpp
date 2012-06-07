/****************************************************************************
Copyright (C) 2010 Kevin Allen

Purpose: join intervals using different logics
         
Arguments :        interval_1_file
                   interval_2_file
Option: -a: output intervals that are contained in both file
Option: -c: output intervals of file one for which at least some part of the
            interval is in the intervals of the second file
        -i: output intervals of file one that are totally included into intervals of file 2 
        -x: output period of times included in file one that is not in file 2

Compile:g++ -Wall -g -o join_intervals join_intervals.cpp ../../lib/libelectro.a
Author:Kevin Allen
Date:12.5.2009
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
  bool with_a_opt=false;
  bool with_c_opt=false;
  bool with_x_opt=false;
  bool with_i_opt=false;
  bool with_t_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=2;
  int non_opt_arguments; // given by the user
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "acxit")) != -1)
    {
      switch (opt)
	{
	case  'a':
	  {
	    with_a_opt=true;
	    break;
	  }
	case  'c':
	  {
	    with_c_opt=true;
	    break;
	  }
	case  'x':
	  {
	    with_x_opt=true;
	    break;
	  }
	case  'i':
	  {
	    with_i_opt=true;
	    break;
	  }
	case 't':
	  {
	    with_t_opt=true;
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
      cerr << prog_name << " takes 2 arguments\n" 
	   <<"interval_file_1 interval_file_2\n";
      cerr << "here is an example\n";
      cerr << prog_name << " file1 file2" << '\n';
      cerr << "interval files are 2 integers per line with a space in between\n";
      cerr << "opt a: combine using a AND logic(time must be in the two intervals)\n"; 
      cerr << "opt c: output intervals of file_1 for which at least some part is in the intervals of the second file\n"; 
      cerr << "opt i:  output intervals of file_1 that are all within one interval of file_2\n";
      cerr << "opt x: output periods of time from file 1 that is not in file 2\n";
      cerr << "opt t: the first file has 3 columns, the first 2 are intervals and last one is a double, works with -c or -i,\n";
      cerr << "you gave " << non_opt_arguments << " arguments\n";
      return (1);
    }
  
  string file_1_name = argv[optind];
  string file_2_name = argv[optind+1];
  int file_1_lines;
  int file_2_lines;
  int* start_1;
  int* end_1;
  double* score_1;
  int* start_2;
  int* end_2;
  int res_int_lines;
  int* start_res;
  int* end_res;


  if (with_t_opt)
    {
      if(with_c_opt==false&&with_i_opt==false)
	{
	  cerr << prog_name << ", option -t works with option -c or -i\n";
	  return 1;
	}
      if(with_a_opt==true||with_x_opt==true)
	{
	  cerr << prog_name << ", option -t works only with option -c or -i\n";
	  return 1;
	}
    }


 // read one file 
  if(! file_length(prog_name,file_1_name,file_1_lines))
    {
      return 1;
    }
  start_1 = new int[file_1_lines];
  end_1 = new int[file_1_lines];
  score_1 = new double [file_1_lines]; // not conditional to simplify
  if (with_t_opt==false)
    {
      if(! read_two_columns_file(prog_name, file_1_name, start_1, end_1, file_1_lines))
	{
	  delete[] start_1;
	  delete[] end_1;
	  delete[] score_1;	  
	  return 1;
	}
    }
  else
    {
      if(! read_three_columns_file(prog_name, file_1_name, start_1, end_1,score_1,file_1_lines))
	{
	  delete[] start_1;
	  delete[] end_1;
	  delete[] score_1;
	  return 1;
	}
      
    }

  if ( ! check_interval_chronology_within(prog_name,file_1_lines,start_1,end_1))
    {
      delete[] start_1;
      delete[] end_1;
      delete[] score_1;
      return 1;
    }
  if (with_a_opt|| with_x_opt)
    {
      join_overlapping_and_adjacent_intervals(prog_name,start_1,end_1,file_1_lines);
    }
  // read the second file
  if(! file_length(prog_name,file_2_name,file_2_lines))
    {
      return 1;
    }
  start_2 = new int[file_2_lines];
  end_2 = new int[file_2_lines];
  if(! read_two_columns_file(prog_name, file_2_name, start_2, end_2, file_2_lines))
    {
      delete[] start_1;
      delete[] end_1;
      delete[] score_1;
      delete[] start_2;
      delete[] end_2;
      return 1;
    }
  if ( ! check_interval_chronology_within(prog_name,file_2_lines,start_2,end_2))
    {
      delete[] start_1;
      delete[] end_1;
      delete[] score_1;
      delete[] start_2;
      delete[] end_2;
      return 1;
    }
  if (with_a_opt || with_x_opt)
    {
      join_overlapping_and_adjacent_intervals(prog_name,start_2,end_2,file_2_lines);
    }
  if (with_a_opt==true)
    {
      // join the intervals using a AND logic
      // to be included, a period of time must be in the two list of intervals
      if((res_int_lines = num_intervals_after_joining_AND(prog_name, start_1, end_1,file_1_lines, start_2, end_2, file_2_lines))==-1)
	{
	  cerr << prog_name << ": problem with chronology in with_a_opt segment\n";
	  delete[] start_1;
	  delete[] end_1;
	  delete[] score_1;
	  delete[] start_2;
	  delete[] end_2;
	  return 1;
	}
      start_res = new int [res_int_lines];
      end_res = new int [res_int_lines];
      if (! join_two_lists_of_intervals_AND(prog_name,
					    start_1,
					    end_1,
					    file_1_lines,
					    start_2,
					    end_2,
					    file_2_lines,
					    start_res,
					    end_res))
	{
	  cerr << prog_name << ": problem with joining two list of intervals AND\n";
	  delete[] start_1;
	  delete[] end_1;
	  delete[] score_1;
	  delete[] start_2;
	  delete[] end_2;
	  delete[] start_res;
	  delete[] end_res;
	  return 1;
	}
      for (int i = 0; i < res_int_lines; i++)
	{
	  cout << start_res[i] << " " << end_res[i] << '\n';
	}
      delete[] start_res;
      delete[] end_res;
    }
   if (with_c_opt)
    {
      // print all the intervals of file_1 for which there is an overlapp with 
      // the intervals of file_2, do not modify intervals of file 1
      for (int i = 0; i < file_1_lines; i++)
	{
	  for (int j = 0; j < file_2_lines; j++)
	    {
	      // if either the start or end of interval_2 is in interval_1, print interval_1
	      if ((start_1[i]>=start_2[j]&&start_1[i]<=end_2[j]) || (end_1[i]>=start_2[j]&&end_1[i]<=end_2[j]))
		{
		  if(with_t_opt)
		    {
		      cout << start_1[i] << " " << end_1[i] << " " << score_1[i] << '\n';
		    }
		  else
		    {
		      cout << start_1[i] << " " << end_1[i] <<  '\n';
		    }
		  j=file_2_lines;// go to next file_1 interval
		}
	    }
	}
    }

   if (with_i_opt)
     {   // print the intervals of file_1 that are all within an interval of file_2
      for (int i = 0; i < file_1_lines; i++)
	{
	  for (int j = 0; j < file_2_lines; j++)
	    {
	      // if either the start or end of interval_2 is in interval_1, print interval_1
	      if ((start_1[i]>=start_2[j])&&(end_1[i]<=end_2[j]))
		{
		  if(with_t_opt)
		    {
		      cout << start_1[i] << " " << end_1[i] << " " << score_1[i] << '\n';
		    }
		  else
		    {
		      cout << start_1[i] << " " << end_1[i] <<  '\n';
		    }
		  j=file_2_lines;// go to next file_1 interval
		}
	    }
	}
    }
  if (with_x_opt) 
    {// print intervals of file 1 that are not part of intervals in file 2
      // the logic to do that is that is that we get the time that is not in file 2, then we join with AND logic
      int num_intervals_reverse;
      int* start_res;
      int* end_res;
      int num_intervals_join;
      int* start_join;
      int* end_join;
      if((num_intervals_reverse=num_intervals_after_reverse( prog_name, start_2,end_2, file_2_lines, start_1[0],end_1[file_1_lines-1]))==-1)
	{
	  cerr << prog_name << " problem with num_intervals_reverse in with_x_opt segment\n";
	  delete[] start_1;
	  delete[] end_1;
	  delete[] score_1;
	  delete[] start_2;
	  delete[] end_2;
	  return 1;
	}
      start_res = new int[num_intervals_reverse];

      end_res= new int[num_intervals_reverse];
      if(intervals_after_reverse(prog_name,start_2, end_2,file_2_lines,start_1[0],end_1[file_1_lines-1], start_res, end_res)==-1)
	{
	  cerr << prog_name << ": problem with function intervals_after_reverse in with_x_opt segment\n";
	  delete[] start_1;
	  delete[] end_1;
	  delete[] score_1;
	  delete[] start_2;
	  delete[] end_2;
	  delete[] start_res;
	  delete[] end_res;
	  return 1;
	}
      if((num_intervals_join= num_intervals_after_joining_AND(prog_name, start_1, end_1, file_1_lines, start_res, end_res,num_intervals_reverse))==-1)
	{
	  cerr << prog_name << " problem with num_intervals_after_joining_AND in with_x_opt segment\n";
	  delete[] start_1;
	  delete[] end_1;
	  delete[] score_1;
	  delete[] start_2;
	  delete[] end_2;
	  delete[] start_res;
	  delete[] end_res;
	  return 1;
	}
      start_join = new int[num_intervals_join];
      end_join = new int[num_intervals_join];
      if (! join_two_lists_of_intervals_AND(prog_name,
					    start_1,
					    end_1,
					    file_1_lines,
					    start_res,
					    end_res,
					    num_intervals_reverse,
					    start_join,
					    end_join))
	{
	  cerr << prog_name << ": problem with joining two list of intervals AND in with_x_opt\n";
	  delete[] start_1;
	  delete[] end_1;
	  delete[] score_1;
	  delete[] start_2;
	  delete[] end_2;
	  delete[] start_res;
	  delete[] end_res;
	  delete[] start_join;
	  delete[] end_join;
	  return 1;
	}
      for (int i = 0 ; i < num_intervals_join; i++)
	{
	  cout << start_join[i] << " " << end_join[i] << '\n';
	}
      delete[] start_res;
      delete[] end_res;
      delete[] start_join;
      delete[] end_join;
    }
  delete[] start_1;
  delete[] end_1;
  delete[] score_1;
  delete[] start_2;
  delete[] end_2;
  return (0);
}
