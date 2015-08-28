/****************************************************************************

Main program for create_whd 

Arguments :	1) spots_file_name
                2) hd_file
                3) up_file_name
                4) max_res_value

Files needed: .up and .spots and .hd

1) load the coordinates from the spots file
2) load the hd file
3) get the time stamps form up
4) make a whl file of a duration of at least max_res_value
	       

output x y hd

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
  if (argc !=  6)
    {
      cerr << '\n';
      cerr 	<< prog_name << " takes 6 arguments" 
		<<" (prog_name spotsfile hdfile upfile max_res_value res_samples_per_whl_sample" << '\n';
      cerr <<"Here is an example: prog_name jc24-1404_01.spots jc24-1404_01.hd jc24-1404_01.up max_res_value res_samples_per_whl_sample" << '\n';
      cerr << '\n';
      return (1);
    }
  
  
  string program_name = argv[0];
  string spots_file_name = argv[1];
  string hd_file_name = argv[2];
  string up_file_name = argv[3];
  int max_res_value;
  sscanf(argv[4], "%d", &max_res_value);
  int res_samples_per_whl_sample = 512;
  sscanf(argv[5], "%d", &res_samples_per_whl_sample);
  
  int* ups;
  int up_lines;
  double* hd;
  int hd_lines;
  double* x_spots;
  double* y_spots;
  int spots_lines;
  
  
  int index_larger=0;
  int index_smaller=0;
  double time_diff;
  double position_diff;
  double hd_diff;
  double proportion;
  double position_x;
  double position_y;
  int previous_index=0;
  double deg;

  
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
  
  
  // read the hd file
  if(! file_length(prog_name,hd_file_name, hd_lines))
    {
      delete[] x_spots;
      delete[] y_spots;
      return 1;
    }
  hd = new  double[hd_lines];
  if(! read_one_column_file(prog_name, hd_file_name, hd, hd_lines))
    {
      delete[] x_spots;
      delete[] y_spots;
      delete[] hd;
      return 1;
    }
  if (hd_lines != spots_lines )
    {
      cerr << prog_name << ": unequal length for " << up_file_name << " and " 
	   << hd_file_name << '\n';
     return 1;
    }
  

  // read the up file
  if(! file_length(prog_name,up_file_name, up_lines))
    {
      delete[] x_spots;
      delete[] y_spots;
      delete[] hd;
      return 1;
    }
  ups = new  int[up_lines];
  if(! read_one_column_file(prog_name, up_file_name, ups, up_lines))
    {
      delete[] x_spots;
      delete[] y_spots;
      delete[] hd;
      delete[] ups;
      return 1;
    }
  if (up_lines != spots_lines )
    {
      cerr << prog_name << ": unequal length for " << up_file_name << " and " 
	   << spots_file_name << '\n';
      return 1;
    }
    
  
 ///// make the whd file here //////
 // the whl file contains a position for every res_samples_per_whl_sample;
 // the first line of whl file = sample res_samples_per_whl_sample of res_file
 //
 ///////////////////////////////////////////////////////////// 
  for (int i = res_samples_per_whl_sample; i < max_res_value; i=i+res_samples_per_whl_sample)
    {
      // find the index of the up for the first value larger than i
      index_larger=0;
      index_smaller=0;
      position_x=-1;
      position_y=-1;
      deg=-1;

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
	 deg=-1;
       }
     
     else
       {	
	 // if one invalid, set to invalid
	 if (x_spots[index_smaller] == -1.0 && x_spots[index_larger] != -1.0 && hd[index_smaller] !=-1.0 && hd[index_larger] != -1.0)
	   {
	     time_diff= ups[index_larger] - ups[index_smaller];
	     proportion=(i-ups[index_smaller])/time_diff;
	     position_diff= x_spots[index_larger] - x_spots[index_smaller];
	     position_x= x_spots[index_smaller] + position_diff * proportion;
	     position_diff= y_spots[index_larger] - y_spots[index_smaller];
	     position_y= y_spots[index_smaller] + position_diff * proportion;
	     
	     hd_diff=hd[index_larger]-hd[index_smaller];
	     if (hd_diff<-180)
	       {hd_diff=(hd[index_larger]+360)-hd[index_smaller];}
	     if (hd_diff>180)
	       {hd_diff=hd[index_larger]-(hd[index_smaller]+360);}
	     deg=hd[index_smaller] + hd_diff * proportion;
	     if (deg<0)
	       { deg=deg+360;}
	     if (deg>360)
	       {deg=deg-360;}
	   }
	 else 
	   {
	     position_x=-1;
	     position_y=-1;
	     deg=-1;
	   }
       } 
     cout << position_x << " " << position_y << " " << deg << '\n';
    }
  
 delete [] ups;
 delete [] hd;
 delete [] x_spots;
 delete [] y_spots;
}


