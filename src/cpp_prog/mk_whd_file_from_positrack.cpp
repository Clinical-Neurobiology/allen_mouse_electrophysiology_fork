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

using namespace std;


/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
 if (argc !=  6)
    {
      cerr << '\n';
      cerr 	<< argv [0] << " takes 6 arguments" 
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
 int num_res_per_whl = 512;
 sscanf(argv[5], "%d", &num_res_per_whl);
 string line;
 int num_lines_up;
 int* time_stamps;
 int num_lines_spots;
 int num_lines_hd;
 double* x_spots;
 double* y_spots;
 double* hd;
 
 // open the spots file
 ifstream spots_file;  
 spots_file.open(spots_file_name.c_str());
 if (spots_file.fail())
  {
  	cerr << "Unable to open " << spots_file_name << '\n';
	cerr << "whi_file" << '\n';
  	return(1);
  }

 // get the number of lines in the spots file
 num_lines_spots = 0;
 while(getline(spots_file,line) != NULL)
   { num_lines_spots++; }
 spots_file.clear();
 spots_file.seekg(0,ios::beg);

 
 // get the x and y from the spots file
 x_spots = new double[num_lines_spots];
 y_spots = new double[num_lines_spots];
 
 for (int i = 0; i < num_lines_spots; i++)
   {
     spots_file >> x_spots[i]; 
     spots_file >> y_spots[i];
   }
 spots_file.close();

 
 // open the hd file 
 ifstream hd_file;
 
 hd_file.open(hd_file_name.c_str());
 if (hd_file.fail())
  {
  	cerr << "Unable to open " << hd_file_name << '\n';
	cerr << argv[0] << '\n';
  	return(1);
  }

 // get the number of lines in the hd file
 num_lines_hd = 0;
 while(getline(hd_file,line) != NULL)
   { num_lines_hd++; }
 hd_file.clear();
 hd_file.seekg(0,ios::beg);

 
 // get the x and y from the spots file
 hd = new double[num_lines_hd];
 for (int i = 0; i < num_lines_hd; i++)
   {
     hd_file >> hd[i]; 
   
   }
 hd_file.close();


 // open the up file
 ifstream up_file;  
 up_file.open(up_file_name.c_str());
 if (up_file.fail())
  {
  	cerr << "Unable to open " << up_file_name << '\n';
	cerr << argv[0] << '\n';
  	return(1);
  }

 // get the number of lines in the spots file
 num_lines_up = 0;
 while(getline(up_file,line) != NULL)
   { num_lines_up++; }
 up_file.clear();
 up_file.seekg(0,ios::beg);

 
 // get the timestamps from the up file
 time_stamps = new int[num_lines_up];
 
 for (int i = 0; i < num_lines_up; i++)
   {
     up_file >> time_stamps[i]; 
   
   }




 if (num_lines_up != num_lines_spots || num_lines_up != num_lines_hd )
   {
     cerr << "unequal length for the following file: " << up_file_name << " " 
	  << spots_file_name << " " << hd_file_name << '\n';
     cerr << argv[0] << '\n';
     return 1;
   }

 ///// make the whl file here //////
 //	
 // the whl file contains a position for every num_res_per_whl;
 // the first line of whl file = sample num_res_per_whl of res_file
 //
 ///////////////////////////////////////////////////////////// 
 int index_larger=0;
 int index_smaller=0;
 double time_diff;
 double position_diff;
 double deg_difference;
 double proportion;
 double position_x;
 double position_y;
 double deg;
 int max_move=5;


 for (int i = num_res_per_whl; i < max_res_value; i=i+num_res_per_whl)
   {
     // find the index of the up for the first value larger than i
     index_larger=0;
     index_smaller=0;
     position_x=-1;
     position_y=-1;
     deg=-1;

     for (int j = 0; j < num_lines_up ; j++)
       {
	 if (time_stamps[j]>i)
	   {
	     index_larger=j;
	     index_smaller=j-1;
	     j = num_lines_up; // to exit inner for loop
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
	 // if invalid before, move backward to find a valid data point
	 if (x_spots[index_smaller] == -1 && index_smaller > max_move)
	   {
	     for (int mv=0; mv < max_move; mv++)
	       {
		 index_smaller--;
		 if (x_spots[index_smaller] != -1 && hd[index_smaller] != -1)
		   {
		     // found valid data point, stop there
		     mv=max_move;
		   }
	       }
	   } 
	 // if invalid after, move forward to find a valid data point
	 if (x_spots[index_larger] == -1 && index_larger+max_move<num_lines_up)
	   {
	     for (int mv=0; mv < max_move; mv++)
	       {
		 index_larger++;
		 if (x_spots[index_larger] != -1 && hd[index_larger] != -1)
		   {
		     // found valid data point, stop there
		     mv=max_move;
		   }
	       }
	   }
	 if (x_spots[index_smaller] != -1 
	     && x_spots[index_larger] != -1 
	     && hd[index_smaller] != -1
	     && hd[index_larger] != -1)
	   {
	     // find the time difference
	     time_diff= time_stamps[index_larger] - time_stamps[index_smaller];
	     proportion=(i-time_stamps[index_smaller])/time_diff;

	     // calculate the x position
	     position_diff= x_spots[index_larger] - x_spots[index_smaller];
	     position_x= x_spots[index_smaller] + position_diff * proportion;

	     // calculate the y position
	     position_diff= y_spots[index_larger] - y_spots[index_smaller];
	     position_y= y_spots[index_smaller] + position_diff * proportion;

	     // calculate the head_direction
	     deg_difference=hd[index_larger] - hd[index_smaller];
	     if (deg_difference<-180)
	       {
		 deg_difference=(hd[index_larger]+360)-hd[index_smaller];
	       }
	     if (deg_difference>180)
	       {
		 deg_difference=hd[index_larger]-(hd[index_smaller]+360);
	       }
	     
	     deg=hd[index_smaller] + deg_difference * proportion;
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

 delete [] time_stamps;
 delete [] x_spots;
 delete [] y_spots;
}


