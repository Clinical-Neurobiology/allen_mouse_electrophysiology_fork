/****************************************************************************
Copyright (C) 2011 Kevin Allen
event_manip
Purpose: play with cycles
         
Arguments : cycle_file  interval_file
Option: -i: print every cycle for which the beginning and end are within an interval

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
  bool with_i_opt=false;
  bool with_e_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=2;
  int non_opt_arguments; // given by the user
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "ie")) != -1)
    {
      switch (opt)
	{
	case  'i':
	  {
	    with_i_opt=true;
	    break;
	  }
	case  'e':
	  {
	    with_e_opt=true;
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
      cerr <<"\n";
      cerr << prog_name << ", " << PACKAGE_NAME << ": " << PACKAGE_VERSION << "\n" << PACKAGE_COPYRIGHT << "\n\n";
      cerr << argv[0] << " takes 2 arguments\n"
	   <<"cycle_file file\n";
      cerr << "here is an example\n";
      cerr << argv[0] << "kaxxx.the.1 int_file" << '\n';
      cerr << "opt i: print the cycles for which the beginning and end are within an interval\n" ;
      cerr << "opt e: print the cycles for which there is an event within\n";
      cerr << "cycle_file should have 2 or 5 columns, interval_file should have 2 columns, event_file should have 1 column\n";
      cerr << "you gave " << non_opt_arguments << " arguments\n";
      return (1);
    }
  if(optind<2)
    {
      cerr << prog_name << " needs at least one option\n";
      return (1);
    }

  if(with_e_opt==true&&with_i_opt==true)
    {
      cerr << prog_name << " should be used with only one option\n";
      return (1);
    }
  
  string file_1_name = argv[optind];
  string file_2_name = argv[optind+1];
  int file_1_lines;
  int file_2_lines;
  int* cycle_1;
  int* cycle_2;
  int* cycle_3;
  int* cycle_4;
  int* cycle_5;
  int* start;
  int* end;
  int* event;
  int num_columns;


  // read one file 
  if(! file_length(prog_name,file_1_name,file_1_lines))
    {
      return 1;
    }

  if (!file_num_columns(prog_name,file_1_name,num_columns))
    {
      return 1;
    }

  if (num_columns!=5 && num_columns!=2)
    {
      cerr << prog_name <<": file " << file_1_name << " needs 2 or 5 columns but had " << num_columns << '\n';
      return 1;
    }

  if (num_columns==5)
    {
      cycle_1= new int[file_1_lines];
      cycle_2= new int[file_1_lines];
      cycle_3= new int[file_1_lines];
      cycle_4= new int[file_1_lines];
      cycle_5= new int[file_1_lines];
      if(! read_five_columns_file(prog_name, file_1_name, cycle_1,cycle_2,cycle_3,cycle_4,cycle_5, file_1_lines))
	{
	  delete[] cycle_1;
	  delete[] cycle_2;
	  delete[] cycle_3;
	  delete[] cycle_4;      
	  delete[] cycle_5;
	  return 1;
	}
    }
  if (num_columns==2)
    {
      cycle_1= new int[file_1_lines];
      cycle_2= new int[file_1_lines];
      if(! read_two_columns_file(prog_name, file_1_name, cycle_1,cycle_2, file_1_lines))
	{
	  delete[] cycle_1;
	  delete[] cycle_2;
	  return 1;
	}
    }


  // read the second file
  if(! file_length(prog_name,file_2_name,file_2_lines))
    {
      return 1;
    }
  // interval file
  if(with_i_opt)
    {
      start = new int[file_2_lines];
      end = new int[file_2_lines];
      if(! read_two_columns_file(prog_name, file_2_name, start,end,file_2_lines))
	{
	  delete[] cycle_1;
	  delete[] cycle_2;
	  if(num_columns==5)
	    {
	      delete[] cycle_3;
	      delete[] cycle_4;      
	      delete[] cycle_5;
	    }
	  delete[] start;
	  delete[] end;
	  return 1;
	}
    }
  // event file
  if(with_e_opt)
    {
      event = new int[file_2_lines];
      if(! read_one_column_file(prog_name, file_2_name, event,file_2_lines))
	{
	  delete[] cycle_1;
	  delete[] cycle_2;
	  if (num_columns==5)
	    {
	      delete[] cycle_3;
	      delete[] cycle_4;      
	      delete[] cycle_5;
	    }
	  delete[] event;
	  return 1;
	}
    }
  if (with_e_opt)
    {
      // print every cycle for which one event is within the cycle
      if(num_columns==5)
	{
	  for (int i=0; i < file_1_lines; i++)
	    {
	      for (int j=0; j < file_2_lines;j++)
		{
		  if(cycle_1[i]<event[j]&&cycle_5[i]>event[j])
		    {
		      cout << cycle_1[i] << " " << cycle_2[i] << " " << cycle_3[i] << " " << cycle_4[i] << " "  << cycle_5[i] << '\n';
		      j=file_2_lines;
		    }
		}
	    }
	}
      if(num_columns==2)
	{
	  for (int i=0; i < file_1_lines; i++)
	    {
	      for (int j=0; j < file_2_lines;j++)
		{
		  if(cycle_1[i]<event[j]&&cycle_2[i]>event[j])
		    {
		      cout << cycle_1[i] << " " << cycle_2[i] << '\n';
		      j=file_2_lines;
		    }
		}
	    }
	}
    }
  
  if (with_i_opt)
    {
      if(num_columns==5)
	{
	  // print every cycle for which cycle_1 is inside an interval
	  for (int i=0; i < file_1_lines; i++)
	    {
	      for (int j=0; j < file_2_lines;j++)
		{
		  if(cycle_1[i]>start[j]&&cycle_1[i]<end[j]&&cycle_5[i]>start[j] &&cycle_5[i]<end[j])
		    {
		      cout << cycle_1[i] << " " << cycle_2[i] << " " << cycle_3[i] << " " << cycle_4[i] << " "  << cycle_5[i] << '\n';
		      j=file_2_lines;
		    }
		}
	    }
	}
      if(num_columns==2)
	{
	  // print every cycle for which cycle_1 is inside an interval
	  for (int i=0; i < file_1_lines; i++)
	    {
	      for (int j=0; j < file_2_lines;j++)
		{
		  if(cycle_1[i]>start[j]&&cycle_1[i]<end[j]&&cycle_2[i]>start[j] &&cycle_2[i]<end[j])
		    {
		      cout << cycle_1[i] << " " << cycle_2[i] << '\n';
		      j=file_2_lines;
		    }
		}
	    }
	}
    }
  
  delete[] cycle_1;
  delete[] cycle_2;
  if (num_columns==5)
    {
      delete[] cycle_3;
      delete[] cycle_4;      
      delete[] cycle_5;
    }
  
  if(with_i_opt)
    {
      delete[] start;
      delete[] end;
    }
  if(with_e_opt)
    {
      delete[] event;
    }
  return (0);
}
