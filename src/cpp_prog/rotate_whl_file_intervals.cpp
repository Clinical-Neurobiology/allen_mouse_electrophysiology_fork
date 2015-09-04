/****************************************************************************
Output: rotate the value in a whl file around the x and y center, using 
        different rotation for a set of intervals 
Author:Kevin Allen
Date:04.09.2015
****************************************************************************/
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
  int num_arg_needed=3;
  int non_opt_arguments; // given by the user
  int opt;
  while ((opt=getopt(argc, argv, "") != -1))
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
      cerr << prog_name << " takes 3 arguments" << '\n';
      cerr << "Example: " << prog_name << " whl_file interval_file res_samples_per_whl_sample\n";
      cerr << "interval_file should have the format: start.res end.res rotation.degree\n";
      cerr << "rotation_degrees should be from 0 and 360\n";
      cerr << '\n';
      return (1);
    }
  string whl_file_name= argv[optind];
  string interval_file_name=argv[optind+1];
  int res_samples_per_whl_sample;
  sscanf(argv[optind+2], "%d", &res_samples_per_whl_sample);
  int whl_lines;
  int interval_lines;

  // pointer for the x and y of whl file
  double* x;
  double* y;
  int* res;
  double* xr;
  double* yr;

  // 
  int* start_interval;
  int* end_interval;
  double* deg;

  // pointer for new coordinates
  double min_x, max_x,min_y,max_y,mid_x,mid_y;


 ////////////////////////////////////////////////
 /////// read the whl file /////////////
 ////////////////////////////////////////////////
 if(! file_length(prog_name,whl_file_name, whl_lines))
   {
     return 1;
   }
 x = new double[whl_lines];
 y = new double[whl_lines];
 if(! read_two_columns_file(prog_name, whl_file_name, x, y, whl_lines))
   {
     delete[] x;
     delete[] y;
     return 1;
   }

 ///////////////////////////////////////////
 ///// read the interval file //////////////
 ///////////////////////////////////////////
 if(! file_length(prog_name,interval_file_name, interval_lines))
   {
     return 1;
   }
 start_interval = new int[interval_lines];
 end_interval = new int[interval_lines];
 deg = new double[interval_lines];
 if(! read_three_columns_file(prog_name, interval_file_name, start_interval, end_interval, deg ,interval_lines))
   {
     delete[] start_interval;
     delete[] end_interval;
     delete[] deg;
     delete[] x;
     delete[] y;
     return 1;
   }

 
 for(int i =0; i < interval_lines;i++)
   {
     if(start_interval[i]>=end_interval[i])
       {
	 cerr << prog_name << "start interval is larger or equal to end of interval at index " << i << '\n';
	 delete[] start_interval;
	 delete[] end_interval;
	 delete[] deg;
	 delete[] x;
	 delete[] y;
	 return 1;
       }
     if(deg[i] <0 || deg[i] >360 )
       {
	 cerr << prog_name << "deg should be between 0 and 360 but was " << deg[i] << '\n';
	 delete[] start_interval;
	 delete[] end_interval;
	 delete[] deg;
	 delete[] x;
	 delete[] y;
	 return 1;
       }

   }


 // get a res value for each whl data point
 res =new int[whl_lines];
 xr = new double [whl_lines];
 yr = new double [whl_lines];
 for(int i = 0; i < whl_lines; i++)
   {
     xr[i]=x[i];
     yr[i]=y[i];
     res[i]=(i+1)*res_samples_per_whl_sample;
   }
 
 // get the min x in whl file that is not -1
 max_x=find_max(whl_lines,x);
 min_x=find_min(whl_lines,x,-1.0);
 max_y=find_max(whl_lines,y);
 min_y=find_min(whl_lines,y,-1.0);
 mid_x=(max_x+min_x)/2;
 mid_y=(max_y+min_y)/2;
 double xx,yy;
 for(int i = 0; i < interval_lines; i++)
   {
     for(int j = 0; j < whl_lines; j++)
       {
	 if(res[j]>=start_interval[i] &&
	    res[j]<=end_interval[i]&&
	    x[j]!=-1&&
	    y[j]!=-1)
	   {
	     // get location relative to middle of data
	     xx=x[j]-mid_x;
	     yy=y[j]-mid_y;
	     rotate_around_origine(xx,yy, xr[j],yr[j],deg[i]);
	     xr[j]=xr[j]+mid_x;
	     yr[j]=yr[j]+mid_y;
	   }
       }
   }

 for(int i = 0; i < whl_lines; i++)
   {
     cout << xr[i] << " " << yr[i] << '\n';
   }




 delete[] start_interval;
 delete[] end_interval;
 delete[] deg;
 delete[] res;
 delete[] x;
 delete[] y;
 return (0);
}

