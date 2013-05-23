/****************************************************************************
Output: rotate the value in a whl file around the x and y center
Author:Kevin Allen
Date:21.05.2013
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
  int num_arg_needed=2;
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
      cerr << prog_name << " takes 2 arguments" << '\n';
      cerr << "Example: " << prog_name << " whl_file rotation_degrees\n";
      cerr << "rotation_degrees should be from 0 and 360, if not it will be adjusted\n";
      cerr << '\n';
      return (1);
    }
  string whl_file_name= argv[optind];
  double deg;
  sscanf(argv[optind+1], "%lf", &deg);
  int whl_lines;
  // pointer for the x and y of whl file
  double* x;
  double* y;
  // pointer for new coordinates
  double min_x, max_x,min_y,max_y,mid_x,mid_y;
  double current_angle,new_angle,new_angle_radian,hypotenuse,x_adjacent=0,y_opposite=0;
  if(deg<0)
   {
     while(deg<0)
       {
	 deg+=360;
	 cerr << "degree adjusted to " << deg << '\n';
       }
   }
 if(deg>360)
   {
     while(deg>360)
       {
	 deg-=360;
	 cerr << "degree adjusted to " << deg << '\n';
       }
   }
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
 // get the min x in whl file that is not -1
 max_x=find_max(whl_lines,x);
 min_x=find_min(whl_lines,x,-1.0);
 max_y=find_max(whl_lines,y);
 min_y=find_min(whl_lines,y,-1.0);
 mid_x=(max_x+min_x)/2;
 mid_y=(max_y+min_y)/2;
 for(int i = 0; i < whl_lines; i++)
   {
     if(x[i]!=-1&&y[i]!=-1)
       {
	 // get location relative to middle of data
	 x[i]=x[i]-mid_x;
	 y[i]=y[i]-mid_y;
	 hypotenuse=sqrt(x[i]*x[i]+y[i]*y[i]);
	 current_angle=hux_heading(x[i],y[i]);
	 new_angle=current_angle+deg;
	 if (new_angle >= 360)
	   {
	     new_angle = new_angle-360;
	   }
	 new_angle_radian=degree_to_radian(new_angle);
	 // now we need the angle from 0 to M_PI/2 (90 deg)
	 while (new_angle_radian > M_PI/2)
	   {
	     new_angle_radian= new_angle_radian-M_PI/2;
	   }
	 
	 // set the new coordinates for the pixel
	 if (new_angle == 0)
	   {
	     x_adjacent=hypotenuse;
	     y_opposite=0;
	   }
	 if (new_angle > 0 && new_angle < 90)
	   {
	     x_adjacent=cos(new_angle_radian)*hypotenuse;
	     y_opposite=sin(new_angle_radian)*hypotenuse;
	    }
	 if (new_angle == 90)
	   {
	     x_adjacent=0;
	     y_opposite=hypotenuse;
	   }
	 if (new_angle > 90 && new_angle < 180)
	   {
	     x_adjacent=0-(cos(M_PI/2-new_angle_radian)*hypotenuse);
	     y_opposite=sin(M_PI/2-new_angle_radian)*hypotenuse;
	   }
	 if (new_angle == 180)
	   {
	     x_adjacent=0-hypotenuse;
	     y_opposite=0;
	   }
	  if (new_angle > 180 && new_angle < 270)
	    {
	      x_adjacent=0-(cos(new_angle_radian)*hypotenuse);
	      y_opposite=0-(sin(new_angle_radian)*hypotenuse);
	    }
	  if (new_angle == 270)
	    {
	      x_adjacent=0;
	      y_opposite=0-hypotenuse;
	    }
	  if (new_angle > 270 && new_angle < 360)
	    {
	      x_adjacent=cos(M_PI/2-new_angle_radian)*hypotenuse;
	      y_opposite=0-(sin(M_PI/2-new_angle_radian)*hypotenuse);
	    }
	  
	  // add the value of the center to the rotated coordinates
	  x_adjacent=x_adjacent+mid_x;
	  y_opposite=y_opposite+mid_y;
	  cout << x_adjacent << " " << y_opposite << '\n';
	}
      else
	{
	  cout << -1.0 << " " << -1.0 << '\n';
	}
    }
  delete[] x;
  delete[] y;
  return (0);
}
