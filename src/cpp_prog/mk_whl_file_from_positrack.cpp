/****************************************************************************
make_whl_file
Arguments:spots_file_name up_file_name max_res_value
Purpose:make a whl file of a duration of at least max_res_value
Compile:g++ -Wall -g -o mk_whl_file mk_whl_file.cpp ../../lib/libelectro.a
Author:Kevin Allen
Date:15.09.2008
****************************************************************************/
#include <string>
#include <iostream>
#include <fstream>
#include <assert.h>
#include "libelectro.h"
#include "../../config.h"
using namespace std;
/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  string prog_name = argv[0];
  if (argc !=  5)
    {
      cerr << '\n';
      cerr << prog_name << ", " << PACKAGE_NAME << ": " << PACKAGE_VERSION << "\n" << PACKAGE_COPYRIGHT << "\n\n";
      cerr 	<< prog_name << " takes 4 arguments" 
		<<" (spotsfile upfile max_res_value res_samples_per_whl_sample" << '\n';
      cerr <<"Here is an example: " << prog_name << " jc24-1404_01.spots jc24-1404_01.up max_res_value res_samples_per_whl_sample" << '\n';
      cerr << '\n';
      return (1);
    }
  string spots_file_name = argv[1];
  string up_file_name = argv[2];
  int max_res_value;
  sscanf(argv[3], "%d", &max_res_value);
  int res_samples_per_whl_sample;
  sscanf(argv[4], "%d", &res_samples_per_whl_sample);
  // to load files
  int* ups;
  int up_lines;
  double* x_spots;
  double* y_spots;
  int spots_lines;
  
  // to do calculations

  int index_larger=0;
  int index_smaller=0;
  double time_diff;
  double position_diff;
  double proportion;
  double position_x;
  double position_y;
  int previous_index=0;
 
  
  if(max_res_value<1)
    {
      cerr << prog_name << ": max_res_value = " << max_res_value << " and should be larger than 0.\n";
      return 1;
    }
  if(res_samples_per_whl_sample<1)
    {
      cerr << prog_name << ": res_samples_per_whl_sample = " << res_samples_per_whl_sample << " and should be larger than 0.\n";
      return 1;
    }

  

 // read the spots file
 if(! file_length(prog_name,spots_file_name, spots_lines))
   {
     return 1;
   }
 x_spots = new double[spots_lines];
 y_spots = new double[spots_lines];
 if(! read_two_columns_file(prog_name, spots_file_name, x_spots, y_spots, spots_lines))
   {
     delete[] x_spots;
     delete[] y_spots;
     return 1;
   }
 // read the up file
 if(! file_length(prog_name,up_file_name, up_lines))
   {
     delete[] x_spots;
     delete[] y_spots;
     return 1;
   }
 ups = new  int[up_lines];
 if(! read_one_column_file(prog_name, up_file_name, ups, up_lines))
	{
	  delete[] x_spots;
	  delete[] y_spots;
	  delete[] ups;
	  return 1;
	}
 if (up_lines != spots_lines )
   {
     cerr << prog_name << ": unequal length for " << up_file_name << " and " 
	  << spots_file_name << '\n';
     return 1;
   }
 ///// make the whl file here ////////////////////////////
 // the first line of whl file = sample 512 of res_file //
 /////////////////////////////////////////////////////////
 for (int i = res_samples_per_whl_sample; i < max_res_value; i=i+res_samples_per_whl_sample)
   {
     // find the index of the up for the first value larger than i
     index_larger=0;
     index_smaller=0;
     position_x=-1;
     position_y=-1;
     for (int j = previous_index; j < up_lines ; j++)
       {
	 if (ups[j]>i)
	   {
	     index_larger=j;
	     index_smaller=j-1;
	     previous_index=j; // to save time on next sample
	     j = up_lines; // to exit inner for loop
	     
	   }
       }
     // if the index_larger is 0 then -1  -1
     // that means that before tracking starts or that it is after it ends
     if (index_larger == 0)
       {
	 position_x=-1;
	 position_y=-1;
       }
     else
       {	
	 if (x_spots[index_smaller] != -1 && x_spots[index_larger] != -1)
	   {
	     time_diff= ups[index_larger] - ups[index_smaller];
	     proportion=(i-ups[index_smaller])/time_diff;
	     position_diff= x_spots[index_larger] - x_spots[index_smaller];
	     position_x= x_spots[index_smaller] + position_diff * proportion;
	     position_diff= y_spots[index_larger] - y_spots[index_smaller];
	     position_y= y_spots[index_smaller] + position_diff * proportion;
	   }
	 else 
	   {
	     position_x=-1;
	     position_y=-1;
	   }
       } 
     cout << position_x << " " << position_y << '\n';
   }
 delete [] ups;
 delete [] x_spots;
 delete [] y_spots;
}
