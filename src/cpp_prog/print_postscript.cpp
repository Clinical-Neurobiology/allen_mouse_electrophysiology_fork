/*************************************************************
Copyright (C) 2010 Kevin Allen
print_postscript
Purpose:create the postscript files from the raw data
        works for autocorrelation, crosscorrelation, 1d map and 2d maps
Arguments: file_with_data [-a][-c][-m][-l][-w][-z number_of_tics]
Compile:g++ -Wall -g -o print_postscript print_postscript.cpp ../../lib/libelectro.a
Author:Kevin Allen
Date:11.06.2009
***************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <sstream>
#include <iostream>
#include <iomanip>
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
  bool with_c_opt=false;
  bool with_a_opt=false;
  bool with_m_opt=false;
  bool with_l_opt=false;
  bool with_w_opt=false;
  bool with_r_opt=false;
  bool with_z_opt=false;
  bool with_g_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=1;
  int number_of_tics; // for z opt
  int non_opt_arguments; // given by the user
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "rcamlwgz:")) != -1)
    {
      switch (opt)
        {
        case  'c':
          {
            with_c_opt=true;
            break;
          }

        case  'g':
          {
            with_g_opt=true;
            break;
          }

        case 'a':
          {
            with_a_opt=true;
            break;
          }
        case 'm':
          {
            with_m_opt=true;
	    break;
          }
        case 'l':
          {
            with_l_opt=true;
            break;
          }
	case 'w':
          {
            with_w_opt=true;
            break;
          }
	case 'r':
	  {
	    with_r_opt=true;
	    break;
	  }
	case 'z':
	  {
	    with_z_opt=true;
	    number_of_tics=atoi(optarg);
	    break;
	  }

        default : 
          {
	    cerr << prog_name << " can be used with the following options\n"
		 << "c for crosscorrelation\n"
		 << "a for autocorrelation\n"
		 << "m for 2d map\n"
		 << "l for 1d map\n"
		 << "w for print in the grey scale\n"
		 << "r for spatial autocorrelation\n"
		 << "g for the map with some green in it\n"
		 << "z for tics on x axis, give the number of tics you want";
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
      cerr << prog_name<< " file [c][a][m][l]"
           << "\n \n";
      cerr <<"Here is an example: "<< prog_name << "auto -a" << '\n';
      cerr << '\n';
      cerr <<"-c, file with crosscorrelation formation: cell1 cell2 time count\n";
      cerr <<"-a, file with autocorrelation format: cellno time count\n";
      cerr <<"-m, file with 2d maps format: cellno x y count\n";
      cerr <<"-l, file with 1d histo format: cellno x count\n";
      cerr <<"-r, file with spatial autocorrelation\n";
      cerr <<"-w, output density plot in grey scale\n";
      cerr << "-g, output the map with green in the map\n";
      cerr <<"-z, put a tics on x axis, give the number of tics you want";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }
  string file_name;
  int file_lines;
  file_name = argv[optind];
  // that is read from the file
  double* x_bin;
  double* y_bin;
  string* cell_1;
  string* cell_2;
  double* score;
  
  // the rest is calculated from the data in file
  double max_x = 0;
  double max_y = 0;
  double min_x = 0;
  int num_x_per_graph;
  double* x_bin_list;
  int total_bins_per_graph = 0;
  // to store data from all graph
  double* red;
  double* green;
  double* blue;
  double* score_in_graph; 
  // pointer to access data from one graph
  double* red_ptr;
  double* green_ptr;
  double* blue_ptr;
  double* score_in_graph_ptr; // pointer for a graph
  // arrays with one value per graph
  string* graph_name; // for identification in file data
  string* graph_title; // to print
  double* max_score_per_graph;
  double* min_score_per_graph; 
  // size of arrays
  int num_graphs=0; 
  int num_scores_in_all_graphs; // all graphs together
  // to create a string from integers
  ostringstream myStream;
  
  ///////////////////
  // print a 2d map//
  ///////////////////
  if (with_m_opt)
    {
      int num_col;
      if (!file_num_columns(prog_name,file_name,num_col))
	{
	  return 1;
	}
      if (num_col!=3&&num_col!=4)
	{
	  cerr << prog_name << ", need a file with 3 or 4 columns\n";
	  return 1; 
	}
      if(! file_length(prog_name,file_name,file_lines))
	{
	  return 1;
	}
      if (num_col==4)
	{
	  //////////////// read the file format: string int int double ////
	 
	  cell_1 = new string [file_lines];
	  x_bin = new double [file_lines];
	  y_bin = new double [file_lines];
	  score = new double [file_lines];
	  if (! read_four_columns_file(prog_name, file_name,cell_1, x_bin, y_bin,score,file_lines))
	    {
	      delete[] cell_1;
	      delete[] x_bin;
	      delete[] y_bin;
	      delete[] score;
	      return 1;
	    }
	}
      if (num_col==3)
	{
	  	  //////////////// read the file format: int int double ////
	  cell_1 = new string [file_lines];
	  x_bin = new double [file_lines];
	  y_bin = new double [file_lines];
	  score = new double [file_lines];
	  if (! read_three_columns_file(prog_name,file_name,x_bin,y_bin,score,file_lines))
	    {
	      delete[] cell_1;
	      delete[] x_bin;
	      delete[] y_bin;
	      delete[] score;
	      return 1;
	    }
	  for (int i = 0; i < file_lines;i++)
	    {
	      cell_1[i]="1"; // 1 is the name of the graph
	    }
	}
      // get the max_x and max_y, assume there is no negative bin value
      max_x=find_max(file_lines,x_bin)+1;// +1 because there is a bin for 0
      max_y=find_max(file_lines,y_bin)+1;
      total_bins_per_graph=(int)(max_x*max_y);
      // get the number of graphs and then the list of unique cells
      num_graphs=find_num_unique(file_lines,cell_1);
      graph_name = new string[num_graphs];
      find_unique(file_lines, cell_1, graph_name);
      // get size of graphs in total 
      num_scores_in_all_graphs = total_bins_per_graph*num_graphs;
      score_in_graph = new double [num_scores_in_all_graphs];
      max_score_per_graph = new double[num_graphs];
      for(int i = 0; i < num_graphs; i++)
	{
	  // get the score read from file into the graphs
	  score_in_graph_ptr=score_in_graph+(i*total_bins_per_graph);
	  get_score_into_graph(graph_name[i], // for the graph
			       max_x,
			       max_y,
			       score_in_graph_ptr,
			       cell_1, // from the file
			       x_bin,
			       y_bin,
			       score,
			       file_lines);
	  // get the max per graph
	  max_score_per_graph[i]=find_max(total_bins_per_graph,score_in_graph_ptr);
	}
      // set the colour of each score
      red= new double [num_scores_in_all_graphs];
      blue= new double [num_scores_in_all_graphs];
      green= new double [num_scores_in_all_graphs];
      for(int i = 0; i < num_graphs; i++)
	{
	  red_ptr=red+(i*total_bins_per_graph);
	  blue_ptr=blue+(i*total_bins_per_graph);
	  green_ptr=green+(i*total_bins_per_graph);
	  score_in_graph_ptr=score_in_graph+(i*total_bins_per_graph);
	  if (with_w_opt == false && with_g_opt==false)
	    {
	      set_colours_dark_blue_red(total_bins_per_graph,
					 score_in_graph_ptr,
					 blue_ptr,
					 green_ptr,
					 red_ptr);
	    }
	  if(with_g_opt==true)
	    {
	      set_colours_blue_green_red(total_bins_per_graph,
				   score_in_graph_ptr,
				   blue_ptr,
				   green_ptr,
				   red_ptr);
	    }
	  if(with_w_opt==true)
	    {
	      set_colours_grey_scale(total_bins_per_graph,
				     score_in_graph_ptr,
				     blue_ptr,
				     green_ptr,
				     red_ptr);
	    }
	}
      graph_title = new string [num_graphs];
      for(int i = 0; i < num_graphs; i++)
	{
	  myStream << "Max: " << fixed << setprecision(2) << max_score_per_graph[i] << " Hz " << graph_name[i];
	  graph_title[i]= myStream.str();
	  myStream.str(""); 
	}
      print_postscript_2d_maps(num_graphs,
			       max_x,
			       max_y,
			       red,
			       green,
			       blue,
			       graph_title,
			       file_name);
      delete[] cell_1;
      delete[] x_bin;
      delete[] y_bin;
      delete[] score;
      delete[] graph_name;
      delete[] max_score_per_graph;
      delete[] score_in_graph;
      delete[] red;
      delete[] blue;
      delete[] green;
      delete[] graph_title;
    }
  
  /////////////////////////////////////////////////
  // print a 2d map autocorrelation////////////////
  /////////////////////////////////////////////////
  // -2 invalid value
  // 0 is mid colour
  // vary from -x to x
  if (with_r_opt)
    {
      int num_col;
      if (!file_num_columns(prog_name,file_name,num_col))
	{
	  return 1;
	}
      if (num_col!=3&&num_col!=4)
	{
	  cerr << prog_name << ", need a file with 3 or 4 columns\n";
	  return 1; 
	}
      //////////////// read the file format: string int int double ////
      if(! file_length(prog_name,file_name,file_lines))
	{
	  return 1;
	}
      if (num_col==4)
	{
	  cell_1 = new string [file_lines];
	  x_bin = new double [file_lines];
	  y_bin = new double [file_lines];
	  score = new double [file_lines];
	  if (! read_four_columns_file(prog_name, file_name,cell_1, x_bin, y_bin,score,file_lines))
	    {
	      delete[] cell_1;
	      delete[] x_bin;
	      delete[] y_bin;
	      delete[] score;
	      return 1;
	    }
	}
      if(num_col==3)
	{
	  //////////////// read the file format: int int double ////
	  cell_1 = new string [file_lines];
	  x_bin = new double [file_lines];
	  y_bin = new double [file_lines];
	  score = new double [file_lines];
	  if (! read_three_columns_file(prog_name,file_name,x_bin,y_bin,score,file_lines))
	    {
	      delete[] cell_1;
	      delete[] x_bin;
	      delete[] y_bin;
	      delete[] score;
	      return 1;
	    }
	  for (int i = 0; i < file_lines;i++)
	    {
	      cell_1[i]="1"; // 1 is the name of the graph
	    }
	}
      // check that the values in the files are from -1 to 1 or 2
      for (int i = 0 ; i < file_lines; i++)
	{
	  if(score[i]<-1&&score[i]!=-2)
	    {
	      cerr << "value is smaller than -1 but not -2: " << score[i] << "\n";
	      delete[] cell_1;
	      delete[] x_bin;
	      delete[] y_bin;
	      delete[] score;
	      return 1;
	    }
	  if(score[i]>1)
	    {
	      cerr <<  "value is larger than 1: " << score[i] << "\n";
	      delete[] cell_1;
	      delete[] x_bin;
	      delete[] y_bin;
	      delete[] score;
	      return 1;
	    }
	}
      
      // get the max_x and max_y, assume there is no negative bin value
      max_x=find_max(file_lines,x_bin)+1;// +1 because there is a bin for 0
      max_y=find_max(file_lines,y_bin)+1;
      total_bins_per_graph=(int)(max_x*max_y);
      // get the number of graphs and then the list of unique cells
      num_graphs=find_num_unique(file_lines,cell_1);
      graph_name = new string[num_graphs];
      find_unique(file_lines, cell_1, graph_name);
      // get size of graphs in total 
      num_scores_in_all_graphs = total_bins_per_graph*num_graphs;
      score_in_graph = new double [num_scores_in_all_graphs];
      max_score_per_graph = new double[num_graphs];
      min_score_per_graph = new double[num_graphs];
      for(int i = 0; i < num_graphs; i++)
	{
	  // get the score read from file into the graphs
	  score_in_graph_ptr=score_in_graph+(i*total_bins_per_graph);
	  get_score_into_graph(graph_name[i], // for the graph
			       max_x,
			       max_y,
			       score_in_graph_ptr,
			       cell_1, // from the file
			       x_bin,
			       y_bin,
			       score,
			       file_lines);
	  // get the max per graph
	  max_score_per_graph[i]=find_max(total_bins_per_graph,score_in_graph_ptr);
	  min_score_per_graph[i]=find_min(total_bins_per_graph,score_in_graph_ptr);
	}
      // set the colour of each score
      red= new double [num_scores_in_all_graphs];
      blue= new double [num_scores_in_all_graphs];
      green= new double [num_scores_in_all_graphs];
      for(int i = 0; i < num_graphs; i++)
	{
	 
	  red_ptr=red+(i*total_bins_per_graph);
	  blue_ptr=blue+(i*total_bins_per_graph);
	  green_ptr=green+(i*total_bins_per_graph);
	  score_in_graph_ptr=score_in_graph+(i*total_bins_per_graph);
	  set_colours_blue_green_red_autocorrelation(total_bins_per_graph,
						     score_in_graph_ptr,
						     blue_ptr,
						     green_ptr,
						     red_ptr);
	  for (int j = 0; j < total_bins_per_graph; j++)
	    {
	      if (score_in_graph_ptr[j]>0)
		{
		  //		  cerr << j << " " << score_in_graph_ptr[j] << " " << red_ptr[j] << " " << blue_ptr[j] << " " << green_ptr[j] << '\n';
		}
	    }
	}
      graph_title = new string [num_graphs];
      for(int i = 0; i < num_graphs; i++)
	{
	  if (max_score_per_graph[i]>min_score_per_graph[i])
	    myStream << "Range " << fixed << setprecision(2)  << -max_score_per_graph[i] << " to " << max_score_per_graph[i] << "  " << graph_name[i];
	  else
	    {
	      myStream << "Range " << fixed << setprecision(2) << min_score_per_graph[i] << " to " << -max_score_per_graph[i] << "  " << graph_name[i];
	    }
	  graph_title[i]= myStream.str();
	  myStream.str(""); 
	}
      print_postscript_2d_maps(num_graphs,
			       max_x,
			       max_y,
			       red,
			       green,
			       blue,
			       graph_title,
			       file_name);
      delete[] cell_1;
      delete[] x_bin;
      delete[] y_bin;
      delete[] score;
      delete[] graph_name;
      delete[] max_score_per_graph;
      delete[] score_in_graph;
      delete[] red;
      delete[] blue;
      delete[] green;
      delete[] graph_title;
    }

  ///////////////////////////////
  // print autocorrelation 1d ///
  ///////////////////////////////

  if (with_a_opt==true)
    {
      //////////////// read the file format: string int double , for autocorrelation ////
      if(! file_length(prog_name,file_name,file_lines))
	{
	  return 1;
	}
      cell_1 = new string [file_lines];
      x_bin = new double [file_lines];
      score = new double [file_lines];
      if (! read_three_columns_file(prog_name, file_name,cell_1, x_bin,score,file_lines))
	{
	  delete[] cell_1;
	  delete[] x_bin;
	  delete[] score;
	  return 1;
	}
    }
  if (with_c_opt==true)
    {
      //////////////// read the file format: string string int double ,for crosscorrelation ////
      if(! file_length(prog_name,file_name,file_lines))
	{
	  return 1;
	}
      cell_1 = new string [file_lines];
      cell_2 = new string [file_lines];
      x_bin = new double [file_lines];
      score = new double [file_lines];
      if (! read_four_columns_file(prog_name, file_name,cell_1,cell_2,x_bin,score,file_lines))
	{
	  delete[] cell_1;
	  delete[] cell_2;
	  delete[] x_bin;
	  delete[] score;
	  return 1;
	}
      // make a signle string for the pair of cells,
      // so that we can use same code for auto and cross
      for (int i = 0; i < file_lines; i++)
	{
	  cell_1[i]=cell_1[i] + " " + cell_2[i];
	}
      delete[] cell_2;
    }
  if (with_a_opt==true||with_c_opt==true)
    {
      // get the number of graphs and then the list of unique cells
      num_graphs=find_num_unique(file_lines,cell_1);
      graph_name = new string[num_graphs];
      find_unique(file_lines, cell_1, graph_name);
      // get the min and max in the x_bin
      max_x=find_max(file_lines,x_bin);
      min_x=find_min(file_lines,x_bin);
      num_x_per_graph=find_num_unique(file_lines,x_bin);
      x_bin_list = new double[num_x_per_graph];
      find_unique(file_lines,x_bin,x_bin_list);
      // get size of graphs in total 
      num_scores_in_all_graphs = num_x_per_graph*num_graphs;
      // get the information relative to individual graphs
      score_in_graph = new double [num_scores_in_all_graphs];
      max_score_per_graph = new double[num_graphs];
      min_score_per_graph = new double[num_graphs]; 
      for(int i = 0; i < num_graphs; i++)
	{
	  // get the score read from file into the graphs
	  score_in_graph_ptr=score_in_graph+(i*num_x_per_graph);
	  get_score_into_graph(graph_name[i], // for the graph
			       x_bin_list,
			       num_x_per_graph,
			       score_in_graph_ptr,
			       cell_1, // from the file
			       x_bin,
			       score,
			       file_lines);
	  // get the max per graph
	  max_score_per_graph[i]=find_max(num_x_per_graph,score_in_graph_ptr);
	  min_score_per_graph[i]=find_min(num_x_per_graph,score_in_graph_ptr);
	  if (min_score_per_graph[i] > 0)
	    {min_score_per_graph[i]=0;}
	}
      print_postscript_histo_band(num_graphs,
				  max_score_per_graph,
				  min_score_per_graph,
				  x_bin_list,
				  num_x_per_graph,
				  score,
				  graph_name,
				  file_name,
				  with_z_opt,
				  number_of_tics); // flag for the tic on x axis
      delete[] cell_1;
      delete[] x_bin;
      delete[] score;
      delete[] graph_name;
      delete[] score_in_graph;
      delete[] max_score_per_graph;
      delete[] min_score_per_graph;
      delete[] x_bin_list;
    }
  return 0;
}
