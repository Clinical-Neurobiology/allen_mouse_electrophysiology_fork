/**************************************************************
raster_plot.cpp
Purpose: print the spike time of cells around series of events
Arguments: res clu events pre_time post_time [-s <sampling_rate>] [-c <list_cells>] [-i <intervals>]
Compile:g++ -Wall -g -o raster_plot raster_plot.cpp ../../lib/libelectro.a
std::cout  cell_id event_no time_of_spike
Author:Kevin Allen
Date:27.12.2008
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
  // parce the arguments from the command line
  int num_arg_needed=5; // required
  int non_opt_arguments; // given by the user
  string prog_name=argv[0];
  bool with_c_opt=false; // flag
  bool with_i_opt=false; // flag
  bool with_s_opt=false; // flag
  string cell_file_name;
  string interval_file_name;
  int sampling_rate=20000; // default, but not used by default
  int opt; // to get the option
  // gnu getopt function to get the options 
  while ((opt=getopt(argc, argv, "c:i:s:")) != -1)
    {
      switch (opt)
	{
	case  'c':
	  {
	    with_c_opt=true;
	    cell_file_name=optarg;
	    break;
	  }
	case 'i':
	  {
	    with_i_opt=true;
	    interval_file_name=optarg;
	    break;
	  }
	case 's':
	  {
	    with_s_opt=true;
	    sampling_rate=atoi(optarg);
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
	   << " resfile clufile events pre_time post_time [-c <file_cell_list>][-i <fileintervals>][-s <sampling_rate>]\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu events 200 200 -s 20000" << '\n';
      cerr << '\n';
      cerr <<"option -c, then give the name of a file containing a list of cells\n";
      cerr <<"option -i, then give the name of a file containing intervals\n";
      cerr <<"option -s, then give the sampling rate\n"
	   <<"with option -s, arguments 4, 5 and output are in ms\n";
      cerr <<"without option -s, arguments 4, 5 and output are in res values\n";
      cerr <<"events is a file with a series of time stamps in res value\n";
      cerr <<"pre_time and post_time is the time before and after the events to look for spikes\n";
      cerr <<"file_cell_list is a list of clu ids with on integer per line\n"
	   <<"file_interval is a list of intervals with one interval per line, two integers seperated by space\n\n";
      cerr << "output: cellno event_no spike time\n\n";
      cerr << "you gave "<<  non_opt_arguments << " arg, needed " <<  num_arg_needed << ":\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }
  // get the required, non-option arguments
  string res_file_name = argv[optind];
  string clu_file_name =  argv[optind+1];
  string event_file_name = argv[optind+2];
  int time_pre;
  int time_post;
  sscanf(argv[optind+3], "%d", &time_pre);
  sscanf(argv[optind+4], "%d", &time_post);
  
  // to get data form the files
  int* res;
  int* clu;
  int* event;
  int* event_pre;
  int* event_post;
  int* event_pre_index;
  int* event_post_index;
  int* cells; // store the clu no for pairs
  int* start_interval; // store the values from the interval file
  int* end_interval;
  int* start_interval_index; // index of the first res value in the interval
  int* end_interval_index; // index of the last res value in the interval
  // to know number of lines in files
  int res_lines = 0;
  int clu_lines = 0;
  int cell_lines = 0;
  int event_lines = 0;
  int interval_lines = 0;
  int num_cells = 0; // from the clu file first line
 
  // check the arguments
  if (time_pre<0)
    {
      cerr << prog_name << ": time_pre should be equal or larger than 0\n;";
      return 1;
    }
  if (time_post<0)
    {
      cerr << prog_name << ": time_post should be equal or larger than 0\n";
      return 1;
    }
  double samples_per_ms=-1; 
  if (with_s_opt)
    {
      if (sampling_rate<=0)
	{
	  cerr << prog_name << ": sampling_rate should be larger than 0 Hz\n";
	  return 1;
	}
      samples_per_ms=(double)sampling_rate/1000.0;
      // need to convert the time from ms to res values
      time_pre=int(time_pre*samples_per_ms);
      time_post=int(time_post*samples_per_ms);
    }
  
  /////////////////////////////////////////////
  //////////////// read the res file//////////
  /////////////////////////////////////////////
  if(! file_length(prog_name,res_file_name, res_lines))
   {
     return 1;
   }
 res = new int [res_lines];
 if(! read_one_column_file(prog_name, res_file_name, res, res_lines))
   {
     delete[] res;
     return 1;
   }
 ////////////////////////////////////////////
 //////////////// read the clu file//////////
 ////////////////////////////////////////////
 if(! file_length(prog_name, clu_file_name, clu_lines))
   {
     delete[] res;
     return 1;
   }
 
 clu = new int[clu_lines-1];
 if(! read_clu_file(prog_name, clu_file_name, clu, clu_lines, num_cells))
   {
     delete[] res;
     delete[] clu;
     return 1;
   }
 ////////////////  check for length of clu and res files ///////////////
 if (res_lines != clu_lines -1)
   {
     cerr <<prog_name <<": problem with the length of " 
	  << res_file_name << " and " << clu_file_name <<'\n';
     delete[] res;
     delete[] clu;
     return 1;
   }
   /////////////////////////////////////////////
  //////////////// read the event file//////////
  /////////////////////////////////////////////
 if(! file_length(prog_name,event_file_name, event_lines))
   {
     return 1;
   }
 event = new int [event_lines];
 if(! read_one_column_file(prog_name, event_file_name, event, event_lines))
   {
     delete[] event;
     delete[] res; 
     delete[] clu;
     return 1;
   }

 // find time before and after for each event
 event_pre = new int [event_lines];
 event_post = new int [event_lines];
 for (int j = 0; j < event_lines ; j++)
   {
     event_pre[j]=event[j]-time_pre;
     event_post[j]=event[j]+time_post;
   }			
 
 // find index in res file fro before event and after event
 event_pre_index = new int [event_lines];
 event_post_index = new int [event_lines];
 if(! res_index_for_intervals(prog_name, 
			      event_lines,
			      event_pre,
			      event_post, 
			      res_lines, 
			      res,
			      event_pre_index,
			      event_post_index))
   {
     cerr << prog_name << ", problem with res_index_for_intervals\n";
     delete[] res;
     delete[] clu;
     delete[] event;
     delete[] event_pre;
     delete[] event_post;
     delete[] event_pre_index;
     delete[] event_post_index;
     return 1;
    }


 ////////////////////////////////////////////////////////////
 //////////////// read the cell list file if needed//////////
 ////////////////////////////////////////////////////////////
 if (with_c_opt==true)
   {
     if(! file_length(prog_name,cell_file_name, cell_lines))
       {
	 delete[] res;
	  delete[] clu;
	  delete[] event;
	  return 1;
	}
      cells = new  int[cell_lines];
      if(! read_one_column_file(prog_name,cell_file_name, cells, cell_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] cells;
	  delete[] event;
	  return 1;
	}
    }
  else // if the option cell list was not given, just create a list of all the cells in clu file
    {
      cell_lines = num_cells;
      cells = new int[cell_lines];
      for (int i = 0; i < num_cells; i++)
	{
	  cells[i]=i+1; // from 1 to num_cells
	}
    }
  /////////////////////////////////////////////////
  //////////////// read the interval file//////////
  /////////////////////////////////////////////////
  if(with_i_opt==true)
    {
      if(! file_length(prog_name,interval_file_name, interval_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] cells;
	  delete[] event;
	  return 1;
	}
      // get the data in the array res_data
      start_interval = new  int[interval_lines];
      end_interval = new int [interval_lines];
      if(! read_two_columns_file(prog_name, interval_file_name, start_interval, end_interval, interval_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] cells;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] event;
	  return 1;
	}
    }
  else // if the option interval was not given, make an interval covering all session
    {
      interval_lines=1;
      start_interval = new  int[interval_lines];
      end_interval = new int [interval_lines];
      start_interval[0]= 0;
      end_interval[0] = res[res_lines-1] + 1; // get the largest res value + 1
    }
  // make sure the intervals are sorted chronologically
  if(! check_interval_chronology(prog_name,interval_lines,start_interval,end_interval))
    {
      delete[] res;
      delete[] clu;
      delete[] cells;
      delete[] start_interval;
      delete[] end_interval;
      delete[] event;
      return 1;
    }
  // get the index in the res file for the beginning and end of interval
  start_interval_index = new int[interval_lines];
  end_interval_index = new int[interval_lines];
  if(! res_index_for_intervals(prog_name, 
			       interval_lines,
			       start_interval,
			       end_interval, 
			       res_lines, 
			       res,
			       start_interval_index,
			       end_interval_index))
    {
      delete[] res;
      delete[] clu;
      delete[] cells;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      delete[] event;
      return 1;
    }
  /// remove what is outside some intervals
  set_res_outside_interval_to_minus_one(interval_lines,
					start_interval_index,
					end_interval_index,
					res_lines,
					res);



  for (int j = 0; j < event_lines ; j++)
    {
      for (int i = 0; i < cell_lines; i++)
	{
	  // from beginning of the time window to the end
	  for (int k = event_pre_index[j] ; k < event_post_index[j]; k++)
	    {
	      if ((clu[k] == cells[i])&& // spikes from that cell and not -1
		  (res[k]!=-1))
		{
		  if (with_s_opt==false) // output in res values
		    {cout << cells[i] << " " << j << " " << res[k]-event[j] << "\n";}
		  else // output in ms 
		    {cout << cells[i] << " " << j << " " << (res[k]-event[j])/samples_per_ms << "\n";}
		}
	    }
	}
    }
  
  ////////////////// free memory /////////////////////////////
  delete[] res;
  delete[] clu;
  delete[] cells;
  delete[] start_interval;
  delete[] end_interval;
  delete[] start_interval_index;
  delete[] end_interval_index;
  delete[] event;
  delete[] event_pre;
  delete[] event_post;
  delete[] event_pre_index;
  delete[] event_post_index;
  return 0;
}
