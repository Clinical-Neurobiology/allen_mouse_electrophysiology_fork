/****************************************************************************
Copyright (C) 2010 Kevin Allen
event_manip
Purpose: play with event files
         
Arguments : event_1_file  event_2_file
Option: -c: for each event of file_1 print the closest event in file_2

Compile:g++ -Wall -g -o join_intervals join_intervals.cpp ../../lib/libelectro.a
Author:Kevin Allen
Date:05.11.2010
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
  bool with_c_opt=false;
  bool with_e_opt=false;
  bool with_f_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=2;
  int non_opt_arguments; // given by the user
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "cef")) != -1)
    {
      switch (opt)
	{
	case  'c':
	  {
	    with_c_opt=true;
	    break;
	  }
	case  'e':
	  {
	    with_e_opt=true;
	    break;
	  }
	case  'f':
	  {
	    with_f_opt=true;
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
      cerr << argv[0] << " takes 2 arguments\n" 
	   <<"event_file_1 file_2\n";
      cerr << "here is an example\n";
      cerr << argv[0] << " file1 file2" << '\n';
      cerr << "opt c: for each time stamp of file1, print the closest time stamp of file2, both files have only one column\n" ;
      cerr << "opt e: print the intervals for which an event is within the interval, file_1 has one column, file_2 has two columns\n";
      cerr << "opt f: print the event for which an event is within the interval, file_1 has one column, file_2 has two columns\n";
      cerr << "you gave " << non_opt_arguments << " arguments\n";
      return (1);
    }
  
  string file_1_name = argv[optind];
  string file_2_name = argv[optind+1];
  int file_1_lines;
  int file_2_lines;
  int* event_1;
  int* event_2;
  int* start;
  int* end;

  if (with_c_opt==true&& with_e_opt==true)
    {
      cerr << prog_name << ": you can't use both -e and -c at the same time\n";
    }
  if (with_f_opt==true&& with_e_opt==true)
    {
      cerr << prog_name << ": you can't use both -e and -f at the same time\n";
    }
  if (with_c_opt==true&& with_f_opt==true)
    {
      cerr << prog_name << ": you can't use both -f and -c at the same time\n";
    }

 // read one file 
  if(! file_length(prog_name,file_1_name,file_1_lines))
    {
      return 1;
    }
  event_1= new int[file_1_lines];
  if(! read_one_column_file(prog_name, file_1_name, event_1, file_1_lines))
    {
      delete[] event_1;
      return 1;
    }

  // read the second file
  if(! file_length(prog_name,file_2_name,file_2_lines))
    {
      return 1;
    }
  if (with_e_opt==false && with_f_opt==false)
    {
      event_2 = new int[file_2_lines];
      if(! read_one_column_file(prog_name, file_2_name, event_2,file_2_lines))
	{
	  delete[] event_1;
	  delete[] event_2;
	  return 1;
	}
    }
  else
    {
      start = new int[file_2_lines];
      end = new int[file_2_lines];
      if(! read_two_columns_file(prog_name, file_2_name, start,end,file_2_lines))
	{
	  delete[] event_1;
	  delete[] start;
	  delete[] end;
	  return 1;
	}
    }
  if (with_c_opt)
    {
      int diff;
      int min_diff;
      int index;
      // for all event_1, print the closest event_2
      for (int i = 0; i < file_1_lines; i++)
	{
	  for (int j = 0; j < file_2_lines; j++)
	    {
	      if(j==0)
		{
		  index=j;
		  diff=event_1[i]-event_2[j];
		  if(diff<0)
		    {
		      diff=0-diff;
		    }
		  min_diff=diff;
		}
	      else
		{
		  diff=event_1[i]-event_2[j];
		  if(diff<0)
		    {
		      diff=0-diff;
		    }
		  if(diff<min_diff)
		    {
		      min_diff=diff;
		      index=j;
		    }
		}
	    }
	  cout << event_2[index] << '\n';
	}
    }
  if(with_e_opt)
    {
      // for each interval, print if there is an event within
      for (int i=0; i < file_2_lines; i++)
	{
	  for (int j=0; j < file_1_lines;j++)
	    {
	      if(event_1[j]>start[i]&&event_1[j]<end[i])
		{
		  cout << start[i] << " " << end[i] << '\n';
		  j=file_1_lines;
		}
	    }
	}
    }

  if(with_f_opt)
    {
      // for each interval, print if there is an event within
      for (int i=0; i < file_2_lines; i++)
	{
	  for (int j=0; j < file_1_lines;j++)
	    {
	      if(event_1[j]>start[i]&&event_1[j]<end[i])
		{
		  cout << event_1[j] << '\n';
		}
	    }
	}
    }



  delete[] event_1;
  if (with_e_opt==false&&with_f_opt==false)
    {
      delete[] event_2;
    }
  else
    {
      delete[] start;
      delete[] end;
    }
  return (0);
}
