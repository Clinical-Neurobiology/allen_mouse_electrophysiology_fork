/****************************************************************************
zigzag_maze_linear_whl.cpp
Purpose:  linearize the position on a zigzag maze
Arguments :	 prog name
                 whl_file
                 a file with as as many vector as you like.
                   
file with vectors should have a vector per line
like that: x1 y1 x2 y2


********  v1
      *   v2
*******   v3
*         v4
*******   v5
      *   v6
*******   v7 etc..
    
Output: linearized position for every whl position
Compile:g++ -Wall -g -o zigzag_maze_linear_whl zigzag_maze_linear_whl.cpp
Author:Kevin Allen
Date:10.10.2008     
****************************************************************************/

#include <string>
#include <iostream>
#include <fstream>
#include <assert.h>
#include <math.h>
#include "../../config.h"
using namespace std;


/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
 string prog_name = argv[0];
 if (argc !=  3)
    {
      cerr << '\n';
      cerr << prog_name << ", " << PACKAGE_NAME << ": " << PACKAGE_VERSION << "\n" << PACKAGE_COPYRIGHT << "\n\n";
      cerr << prog_name << " takes 3 arguments" << '\n';
      cerr << "Example: " << prog_name << " whl_file vec_file\n";
      cerr << "vec file is like that: x1 y1 x2 y2\n";
      cerr << '\n';
      return (1);
    }

 string whl_file_name = argv[1];
 string vec_file_name = argv[2];
 ifstream whl_file;
 ifstream vec_file;
 int whl_lenght=0;
 int num_vectors=0;
 string line;
 
 // pointer for the x and y position of rats
 double* x;
 double* y;

 // pointer for the points in the vector
 double* v_x_1;
 double* v_y_1;
 double* v_x_2;
 double* v_y_2;
 
 // variables for calculations
 double* xx;
 double* yy;
 double* distance;
 double lin_position; // ouput
 double* vector_length; 
 

 //////////////// load the whl data in memory //////////////////////
 whl_file.open(whl_file_name.c_str());
 while(getline(whl_file,line) != NULL)
   { whl_lenght++; }
 whl_file.clear();
 whl_file.seekg(0,ios::beg);
 if (whl_lenght <= 0)
   {
     cerr << prog_name << ": " << whl_file_name << " length is 0\n" << '\n';
     return 1;
   }
 
 // get the data in the array whl_data
 x = new double[whl_lenght];
 y = new double[whl_lenght];
 
 for(int i = 0; i < whl_lenght; i++)
   {
     whl_file >> x[i] >> y[i];
   }
 whl_file.close();


 /////////////////// load the vector file ////////////////////////////

 vec_file.open(vec_file_name.c_str());
 while(getline(vec_file,line) != NULL)
   {num_vectors++;}
 vec_file.clear();
 vec_file.seekg(0,ios::beg);
 if (num_vectors <= 0)
   {
     cerr << prog_name << ": " << vec_file_name << "is empty" << '\n';
     return 1;
   }

// get the data in the array maze_vector_data
 v_x_1 = new double[num_vectors];
 v_y_1 = new double[num_vectors];
 v_x_2 = new double[num_vectors];
 v_y_2 = new double[num_vectors];
 vector_length = new double[num_vectors]; // store the length of vectors
 distance = new double [num_vectors];
 xx = new double[num_vectors];
 yy = new double[num_vectors];



 for(int i = 0; i < num_vectors; i++)
   {
     vec_file >> v_x_1[i] >> v_y_1[i] >> v_x_2[i] >> v_y_2[i]; 
   }
 vec_file.close();


 ////////////////////// find the vectors with the shortest distance //////////
 double a; // 
 double b;
 double c; //
 double d;  
 double dot;
 double len_sq;
 double param; 
 int index_small=0;
 double small_dist=0;
 double point_x=0;
 double point_y=0;
 
 
 for (int i = 0; i < num_vectors; i++)
   {
     //pythagoras
     vector_length[i] = sqrt (((v_x_2[i] - v_x_1[i]) * 
			       (v_x_2[i] - v_x_1[i])) 
			      + ((v_y_2[i] - v_y_1[i]) * 
				 (v_y_2[i] - v_y_1[i])));
   }


 // loop for all the whl position
 for(int i = 0; i < whl_lenght; i++)
   {
     if (x[i] == -1 || y[i] ==-1) // -1,-1 stays -1
       {
	 lin_position = -1;
       }
     else
       {
	 // find the distance between whl position
	 // and the closest point on each vector
	 for (int j = 0; j < num_vectors; j++)
	   {
	     a = (x[i] - v_x_1[j]);
	     b = (y[i] - v_y_1[j]);
	     c = (v_x_2[j] - v_x_1[j]);
	     d = (v_y_2[j] - v_y_1[j]);       
	     dot = a * c + b * d; 
	     len_sq = c * c + d * d;
	     param = dot / len_sq;
	     if(param < 0)
	       {
		 xx[j] = v_x_1[j];
		 yy[j] = v_y_1[j];
	       }
	     else if(param > 1)
	       {
		 xx[j] = v_x_2[j];
		 yy[j] = v_y_2[j];
	       }
	     else
	       {
		 xx[j] = v_x_1[j] + param * c;
		 yy[j] = v_y_1[j] + param * d;
	       }
	     
	     distance[j] = sqrt (((x[i] - xx[j]) * (x[i] - xx[j])) + 
				 ((y[i] - yy[j]) * (y[i] - yy[j])));
	   }

	 //////////////// get the closest vector //////////////////
	 for (int j = 0; j < num_vectors; j++)
	   {
	     if ( j == 0)
	       {
		 index_small = j;
		 small_dist = distance[j];
		 point_x = xx[j];
		 point_y = yy[j];
	       }
	     else
	       {
		 if (distance[j] < small_dist)
		   {
		     index_small = j;
		     small_dist = distance[j];
		     point_x = xx[j];
		     point_y = yy[j];
		   }
	       }
	   }
	 /// find linear distance  //
	 // first add the distance from the beginning of the closest vector
	 lin_position =  sqrt((point_x  - v_x_1[index_small]) * 
			  (point_x - v_x_1[index_small]) 
			  + (point_y - v_y_1[index_small])  * 
			  (point_y - v_y_1[index_small])); 
	 // second add the lenght of all the vector that came before the closest
     	 for (int i=0; i < index_small; i++)
	   {
	     lin_position=lin_position + vector_length[i];
	   }
       }
     cout << lin_position << '\n';
   }
 

 delete[] v_x_1;
 delete[] v_y_1;
 delete[] v_x_2;
 delete[] v_y_2;
 delete[] x;
 delete[] y;
 delete[] xx;
 delete[] yy;
 delete[] vector_length;
 return (0);
}
