#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <iostream>
#include <assert.h>
#include <math.h>
#include "libelectro.h"
using namespace std;
void get_score_into_graph(string graph_name, // for the graph
			  double x_bin, // num x bins
			  double y_bin, // num y bins
			  double* graph_score,
			  string* name, // from the file
			  double* x,
			  double* y,
			  double* score,
			  int num_lines)
{
  /* get the values that were read from a file and put them into 
     the arrays containing graph data
  */
  int index;
  int total_bins=(int)(x_bin*y_bin);
  set_array_to_value(graph_score,total_bins,-1);
  for(int i = 0; i < num_lines; i++)
    {
      if (name[i] == graph_name)
	{
	  index = (int)(x[i]*y_bin + y[i]);
	  assert(index<total_bins);
	  graph_score[index] = score[i];
	}
    }
}
void get_score_into_graph(string graph_name, // for the graph
			  double* bin_list,
			  int num_bins_in_list,
			  double* graph_score,
			  string* name, // from the file
			  double* x,
			  double* score,
			  int num_lines)
{
  /* get the values that were read from a file and put them into 
     the arrays containing graph data
  */
  set_array_to_value (graph_score,num_bins_in_list,-1);
  for(int i = 0; i < num_bins_in_list; i++)
    {
      for(int j = 0; j < num_lines; j++)
	{
	  if (name[j] == graph_name && x[j]==bin_list[i])
	    {
	      graph_score[i] = score[j];
	    }
	}
    }
}

void set_colours_blue_green_red(int num_data,
				double* data,
				double* blue,
				double* green,
				double* red)
{
  /* set the colour for the bins of one map */

  // find the maximum 
  double max = 0;
  double distance;
  max=find_max(num_data,data);
  for (int i = 0; i < num_data; i++)
    {
      if(data[i] == -1)
	{
	  // set to white
	  red[i] = 1;
	  green[i] = 1;
	  blue[i] = 1;
	}
      
      if (data[i] == 0)
	{
	  // set to blue
	  blue[i] = 1;
	  green[i] = 0;
	  red[i] = 0;
	}
      
      if ((data[i] > 0) && (data[i] <= max/4))
	{
	  distance = (max/4 - data[i])/(max/4);
	  blue[i] = 1;
	  red[i] = 0;
	  green[i] = 1 - distance;
	}
      if ((data[i] > max/4) && (data[i] <= max/2))
	{
	  distance = (max/2 - data[i])/(max/4);
	  blue[i] = 1 - (1 - distance);
	  green[i] = 1;
	  red[i] = 0;
	}
      if ((data[i] > max/2) && (data[i] <= max/4*3))
	{
	  distance = (max/4*3 - data[i])/(max/4);
	  blue[i] = 0;
	  green[i] = 1;
	  red[i] = 1 - distance;
	}
      if((data[i] > max/4*3) && (data[i] <= max))
	{
	  distance = (max - data[i])/(max/4);
	  blue[i] = 0;
	  green[i] = 1 - (1-distance);
	  red[i] = 1;
	}
    }
}


void set_colours_blue_green_red_autocorrelation(int num_data,
						double* data,
						double* blue,
						double* green,
						double* red)
{
  /* set the colour for the data of one autocorrelation
     blue is -1 and red is 1
  */
  double * new_data;
  new_data = new double [num_data];
  // move the data so that invalid = -1 and that the score varies from 0 to 2 (+1)
  for (int i = 0; i < num_data;i++)
    {
      new_data[i] =data[i]+1;
    }
  // recycle the function used for place firing map
  set_colours_dark_blue_red(num_data,
			    new_data,
			    blue,
			    green,
			    red);

  delete[] new_data;
}
void set_colours_blue_red(int num_data,
			  double* data,
			  double* blue,
			  double* green,
			  double* red)
{
  /* set the colour for one map, from blue to red */
  // find the maximum 
  double max = 0;
  double distance;
  max=find_max(num_data,data);
  for (int i = 0; i < num_data; i++)
    {
      if(data[i] == -1)
	{
	  // set to white
	  red[i] = 1;
	  green[i] = 1;
	  blue[i] = 1;
	}
      
      if (data[i] == 0)
	{
	  // set to blue
	  blue[i] = 1;
	  green[i] = 0;
	  red[i] = 0;
	}

      if ((data[i] > 0) && (data[i] <= max/3))
	{
	  distance = (max/3 - data[i])/(max/3);
	  blue[i] = 1;
	  red[i] = 0;
	  green[i] = 1 - distance;
	}
      if ((data[i] > max/3) && (data[i] <= max/3*2))
	{
	  distance = (max/3*2 - data[i])/(max/3);
	  blue[i] = 1 - (1 - distance);
	  green[i] = 1;
	  red[i] = 1 - distance;
	}
      if ((data[i] > max/3*2) && (data[i] <= max))
	{
	  distance = (max - data[i])/(max/3);
	  blue[i] = 0;
	  green[i] = 1 - (1 - distance);
	  red[i] = 1;
	}
    }
}

void set_colours_dark_blue_red(int num_data,
				    double* data,
				    double* blue,
				    double* green,
				    double* red)
{
  /* set the colour for one map, from blue to red 
     the range of colour is devided in 7 parts
  */
  // find the maximum 
  int parts=7;
  double max = 0;
  double distance;
  max=find_max(num_data,data);
  for (int i = 0; i < num_data; i++)
    {
      if(data[i] == -1)
	{
	  // set to white
	  red[i] = 1;
	  green[i] = 1;
	  blue[i] = 1;
	}
      if (data[i] == 0)
	{
	  // set to dark blue
	  blue[i] = .5;
	  green[i] = 0;
	  red[i] = 0;
	}

      if ((data[i] > max/parts*0) && (data[i] <= max/parts*1)) 
	{
	  distance = (max/parts*1-data[i])/(max/parts*1); // proportion of the range, starting at 1 down to 0
	  blue[i] = 1- (distance/(2)) ; // start at .5 and goes to 1
	  red[i] = 0;
	  green[i] = 0;
	}
      // parts 2 and 3
      if ((data[i] > max/parts*1) && (data[i] <= max/parts*3))
	{
	  distance = (max/parts*3-data[i])/(max/parts*2);
	  blue[i] = 1;
	  red[i] = 0;
	  green[i] = 1 - distance;
	}
      // parts 4 and 5
      if ((data[i] > max/parts*3) && (data[i] <= max/parts*5))
	{
	  distance = (max/parts*5 - data[i])/(max/parts*2);
	  blue[i] = 1 - (1 - distance);
	  green[i] = 1;
	  red[i] = 1 - distance;
	}
      // parts 6 and 7
      if ((data[i] > max/parts*5) && (data[i] <= max))
	{
	  distance = (max-data[i])/(max/parts*2);
	  blue[i] = 0;
	  green[i] = 1 - (1 - distance);
	  red[i] = 1;
	}
      /* code if you want to go to dark red
      if ((data[i] > max/parts*5) && (data[i] <= max/parts*7))
	{
	  distance = (max/parts*7-data[i])/(max/parts*2);
	  blue[i] = 0;
	  green[i] = 1 - (1 - distance);
	  red[i] = 1;
	}
	if ((data[i] > max/parts*7) && (data[i] <= max)) 
	{
	distance = (max-data[i])/(max/parts*1); // proportion of the range, starting at 1 down to 0
	blue[i] = 0;
	green[i] = 0;
	red[i] = 1 - (1-distance)/2;
	cerr << red[i] << '\n';
	}
      */
    }
}


void set_colours_grey_scale(int num_data,
			    double* data,
			    double* blue,
			    double* green,
			    double* red)
{
  /* set the color for one map, in the grey scale */
  double max = 0;
  max=find_max(num_data,data);
  for (int i = 0; i < num_data; i++)
    {
      if(data[i] == -1)
	{
	  // set to white
	  red[i] = 1;
	  green[i] = 1;
	  blue[i] = 1;
	}
      else
	{
	  blue[i] = 1-(max-data[i])/max;
	  green[i] = 1 - (max-data[i])/max;
	  red[i] = 1 - (max-data[i])/max;
	}
    }
  
}
  
void print_postscript_2d_maps(int num_maps,
			      double max_x, 
			      double max_y,
			      double* red,
			      double* green,
			      double* blue,
			      string* map_names,
			      string title)
{
  /* function to print several 2d maps */
  int max_x_int=(int)max_x;
  int max_y_int=(int)max_y;
  int array_size = num_maps * max_x_int*max_y_int;
  double map_size_x = 3;
  double map_size_y = 3;
  double bin_size_x = 0;
  double bin_size_y = 0;
  // so that the printout is not distorted
  if (max_x_int >= max_y_int)
    {
      bin_size_x = map_size_x/max_x_int;
      bin_size_y = map_size_y/max_x_int;
    }
  else
    {
      bin_size_x = map_size_x/max_y_int;
      bin_size_y = map_size_y/max_y_int;
    }
  double x_spacing = 1;
  double x_margin = 1;
  double y_spacing = 0.5;
  double y_margin = 25; // 25.7 cm from bottum of page
  double x_origine;
  double y_origine;
  int index;
  int maps_per_row = 5;
  int maps_per_column = 8;
  int maps_per_page = maps_per_row * maps_per_column;
  int cell_in_page = 0;
  double set_scale = 72 * 0.39;  // 1 = 1cm
  double linewidth = 0.3;
  int page_number = 1;
  int num_pages = (num_maps / maps_per_page) + 1; 
  double title_x_position = 2;
  double title_y_position = 28.5;
  double title_font_size = .6;
  double map_title_font_size = .3;

  // header in file
  cout << "%!PS-Adobe-2.0" << '\n';
  cout << '\n';
  cout << set_scale << " " << set_scale << " scale" <<'\n';
  cout << linewidth << " " << "setlinewidth" << '\n';

  // print the title
  cout << "/Helvetica findfont" << '\n';
  cout << title_font_size << " scalefont setfont" <<'\n';
  cout << title_x_position << " " << title_y_position << " moveto" << '\n';
  cout << "(" << page_number << "/" << num_pages << "   " << title << ") show" << "\n\n";
  

  for (int i = 0; i < num_maps; i++)
  {
    

    // get buttom left coordinates of that map in the page
    cell_in_page = (i%maps_per_page);
    x_origine = x_margin + ((cell_in_page%maps_per_row) * ((bin_size_x*max_x_int) + x_spacing));
    y_origine = y_margin - ((cell_in_page/maps_per_row) * ((bin_size_y*max_y_int) + y_spacing));

   
    // print one map
  // print the title of each map
    cout << "/Helvetica findfont" << '\n';
    cout << "0 0 0 setrgbcolor" << '\n';
    cout << linewidth << " " << "setlinewidth" << '\n';
    cout << map_title_font_size << " scalefont setfont" <<'\n';
    cout << x_origine + (bin_size_x * max_x_int)/6 << " " << y_origine + (max_y_int * bin_size_y)+0.1 << " moveto" << '\n';
    cout << "(" << map_names[i] << ") show" << "\n\n";
    
    for(int x = 0; x < max_x_int; x++)
      {
	for(int y = 0; y < max_y_int; y++)
	  {
	    	index = ((i*max_x_int*max_y_int) + (x*max_y_int)+ y);
		assert(index < array_size);
	    // if white don't print anything....
	    if (!(red[index]==1 && green[index]==1 && blue[index]==1))
	      {
		
	
		// set the colour
		cout << red[index]
		     << " "
		     << green[index]
		     << " "
		     << blue[index]
		     << " "
		     <<"setrgbcolor" 
		     << '\n'
		  // origine of that cell
		     << "newpath" 
		     << '\n'
		     << x_origine + (bin_size_x * x)
		     << " " 
		     << y_origine + (y * bin_size_y)
		     << " " 
		     << "moveto" 
		     << '\n'
		  
		  // draw the bin;
		     << bin_size_x
		     << " "
		     << "0"
		     << " "
		     << "rlineto"
		     << '\n'
		     << "0" 
		     << " "
		     << bin_size_y
		     << " "
		     << "rlineto"
		     << '\n'
		     << "-" <<bin_size_x
		     << " "
		     << "0"
		     << " "
		     << "rlineto"
		     << '\n'
		     << "closepath" 
		     << '\n'
		     << "fill" << '\n'
		     << "stroke" 
		     << '\n'
		     << '\n';
	      }
	  }
      }
    // if end of file
    if (i == num_maps-1)
      {	
	cout << "showpage" << '\n';
      }
    else
      {
	// maybe we need a new page
	if (cell_in_page == maps_per_page - 1)
	  {
	    page_number++;
	    cout << "showpage" << '\n';
	    cout << set_scale << " " << set_scale << " scale" <<'\n';
	    cout << linewidth << " " << "setlinewidth" << '\n';
	    cout << "/Helvetica findfont" << '\n';
	    cout << title_font_size << " scalefont setfont" <<'\n';
	    cout << title_x_position << " " 
		 << title_y_position << " moveto" << '\n';
	    cout << "(" << page_number << "/" << num_pages << "   " << title << ") show" << "\n\n";
	  }
      }
  }
}
void print_postscript_histo_band(int num_graphs,
				 double* max_per_graph,
				 double* min_per_graph,
				 double* bin_list,
				 int num_bins_per_graph,
				 double* score,
				 string* map_names,
				 string title,
				 bool with_tics_x_axis,
				 int number_x_tics)
{
  if ((with_tics_x_axis==true)&&(number_x_tics<0))
    {
      cerr << "In print_postscript_histo_band\n"
	   << "number_x_tics should be larger than 0\n";
      // cancel the drawing of x tics
      with_tics_x_axis=false;
    }
  /* functions to print several histo */
  double* score_ptr;
  double set_scale = 72 * 0.39;  // 1 = 1cm

  // organisation of the page
  double page_size_x = 21;
  double page_size_y = 29.7;
  double x_margin = 1.5; // margin at the left and right of page
  double y_margin = 1.5; // margin at the bottom and top
  double y_space_for_page_title=.5;
  double x_graph_spacing = .5; // spacing between graphs
  double y_graph_spacing = .5; // spacing between graphs

  // organisation of each graph
  double map_size_x = 3; // for one graph
  double map_size_y = 3.5; // for one graph
  // this is how the graph is divided
  double y_space_for_graph_title = 0.25;
  double x_space_for_scale=0.25;
  double y_space_for_scale=0.25;
  double x_space_for_axis_title=.25;
  double y_space_for_axis_title=.25;
  double bin_size_x; // size of 1 bin
  double bin_size_y; // size of 1
  double x_origine; // origine of a graph left
  double y_origine; // origine of a graph bottum
  
  int maps_per_row = (int)((page_size_x - 2*x_margin)/(map_size_x+x_graph_spacing));
  int maps_per_column = (int)((page_size_y - 2*y_margin - y_space_for_page_title)/(map_size_y+y_graph_spacing));
  int maps_per_page = (int)(maps_per_row * maps_per_column);
  
  int cell_in_page = 0; // counter
  double linewidth = 0.05;
  int page_number = 1;
  int num_pages = (num_graphs / maps_per_page) + 1; 

  double increase_per_x_bin;

  double title_x_position = page_size_x/2; // mid of page
  double title_y_position = page_size_y-y_margin-y_space_for_page_title/2;
  double title_font_size = .6;
  double map_title_font_size = .3;
  double x_axis_title_font_size = .25;
  // header in file
  cout << "%!PS-Adobe-2.0" << '\n';
  cout << '\n';
  cout << set_scale << " " << set_scale << " scale" <<'\n';
  cout << linewidth << " " << "setlinewidth" << '\n';
  // print the title
  cout << "/Helvetica findfont" << '\n';
  cout << title_font_size << " scalefont setfont" <<'\n';
  cout << title_x_position << " " << title_y_position << " moveto" << '\n';
  cout << "(" << title << " " <<  page_number << "/" << num_pages << "   " << title << ")"
       <<  " dup stringwidth pop 2 div neg 0 rmoveto show" << "\n\n";
  
  // print each graph
  for (int i = 0; i < num_graphs; i++)
    {
      score_ptr = score + num_bins_per_graph*i;
      bin_size_x = (map_size_x-x_space_for_axis_title-x_space_for_scale)/num_bins_per_graph;
      increase_per_x_bin= bin_list[num_bins_per_graph-1]-bin_list[num_bins_per_graph-2];


      if (max_per_graph[i]-min_per_graph[i]!=0)
	{ bin_size_y = (map_size_y-y_space_for_graph_title-y_space_for_scale-y_space_for_graph_title)/(max_per_graph[i]-min_per_graph[i]);}
      else{bin_size_y=0;}

      // get buttom left coordinates of that map in the page
      cell_in_page = (i%maps_per_page);
      x_origine = x_margin + ((cell_in_page%maps_per_row)* (map_size_x + x_graph_spacing));
      y_origine = (page_size_y - y_margin) - 
	((cell_in_page/maps_per_row+1) * (map_size_y + y_graph_spacing));
        
      // print the title of each map
      cout << "/Helvetica findfont" << '\n';
      cout << "0 0 0 setrgbcolor" << '\n';
      cout << linewidth << " " << "setlinewidth" << '\n';
      cout << map_title_font_size << " scalefont setfont" <<'\n';
      cout << x_origine + x_space_for_axis_title+x_space_for_scale +
	((map_size_x- x_space_for_axis_title-x_space_for_scale)/2) << " " 
	   << y_origine + map_size_y - y_space_for_graph_title+.1 << " moveto" << '\n';
      cout << "(" << map_names[i] << ") dup stringwidth pop 2 div neg 0 rmoveto show" << "\n\n";
  
     
      // print min value for x axis
      cout << "/Helvetica findfont" << '\n';
      cout << "0 0 0 setrgbcolor" << '\n';
      cout << linewidth << " " << "setlinewidth" << '\n';
      cout << x_axis_title_font_size << " scalefont setfont" <<'\n';
      cout << x_origine + x_space_for_axis_title + x_space_for_scale << " " 
	   << y_origine + y_space_for_axis_title  << " moveto" << '\n';
      cout << "(" << bin_list[0] << "ms) dup stringwidth pop 2 div neg 0 rmoveto show" << "\n\n";
      
      // print max value for x axis
      cout << x_origine + map_size_x  << " " 
	   << y_origine + y_space_for_axis_title  << " moveto" << '\n';
      cout << "(" << bin_list[num_bins_per_graph-1]+increase_per_x_bin << "ms) dup stringwidth pop 2 div neg 0 rmoveto show " << "\n\n";

      // print the min y axis
      cout << x_origine + x_space_for_axis_title  + x_space_for_scale-.1 << " " 
	   << y_origine + y_space_for_axis_title + x_space_for_scale << " moveto"  << '\n';
      cout << "(" << min_per_graph[i] << ") dup stringwidth pop neg 0 rmoveto show" << "\n\n";
      
      // print the max y axis
      cout << x_origine + x_space_for_axis_title + x_space_for_scale-.1 << " " 
	   << y_origine + map_size_y - y_space_for_graph_title -  x_axis_title_font_size/2<< " moveto"  << '\n';
      cout << "(" << max_per_graph[i] << ")dup stringwidth pop neg 0 rmoveto show" << "\n\n";
      
      // draw the x axis
      cout << linewidth << " " << "setlinewidth" << '\n';
      cout << "newpath" 
	   << '\n'
	   << x_origine + x_space_for_axis_title + x_space_for_scale
	   << " " 
	   << y_origine + y_space_for_axis_title + y_space_for_scale
	   << " " 
	   << "moveto" 
	   << '\n'
	   <<  map_size_x-x_space_for_axis_title - x_space_for_scale
	   << " "
	   << "0"
	   << " "
	   << "rlineto"
	   << '\n'
	   << "stroke" 
	   << '\n'
	   << '\n';
      // draw the y axis
      cout << "newpath" 
	   << '\n'
	   << x_origine  + x_space_for_axis_title + x_space_for_scale
	   << " " 
	   << y_origine  + y_space_for_axis_title + y_space_for_scale
	   << " " 
	   << "moveto" 
	   << '\n'
	
	   << "0" 
	   << " "
	   << map_size_y - y_space_for_axis_title - y_space_for_scale - y_space_for_graph_title
	   << " "
	   << "rlineto"
	   << '\n'
	   << "stroke" 
	   << '\n'
	   << '\n';
      // draw tics on x axis
      if(with_tics_x_axis)
	{
	  // set the colour
	  cout << 1
	       << " "
	       << 0
	       << " "
	       << 0
	       << " "
	       <<"setrgbcolor" 
	       << '\n';
	  cout << linewidth/2 << " " << "setlinewidth" << '\n';
	  for(int j = 0; j < number_x_tics; j++)
	    {
	      cout << "newpath" 
		   << '\n'
		   << x_origine + x_space_for_axis_title + x_space_for_scale + (j+1)*( map_size_x-x_space_for_axis_title - x_space_for_scale)/(number_x_tics+1)
		   << " " 
		   << y_origine + y_space_for_axis_title + y_space_for_scale
		   << " " 
		   << "moveto" 
		   << '\n'
		   << "0"
		   << " "
		   << "-" << linewidth*1.2
		   << " "
		   << "rlineto"
		   << '\n'
		   << "stroke" 
		   << '\n'
		   << '\n';
	    }	  
	} // end of x tics section
      cout << linewidth << " " << "setlinewidth" << '\n';
       // set the colour
       cout << .0
	    << " "
	    << .0
	    << " "
	    << .0
	    << " "
	    <<"setrgbcolor" 
	    << '\n';
       
       // draw the bins
       for (int j = 0; j < num_bins_per_graph; j ++)
	 {
	   cout << "newpath" 
		<< '\n'
		<< x_origine  + x_space_for_axis_title + x_space_for_scale + (bin_size_x * j)
		<< " " 
		<< y_origine  + y_space_for_axis_title + y_space_for_scale
		<< " " 
		<< "moveto" 
		<< '\n'
	     
		<< bin_size_x 
		<< " "
		<< "0"
		<< " "
		<< "rlineto"
		<< '\n'
	     
		<< "0" 
		<< " "
		<< bin_size_y * score_ptr[j]
		<< " "
		<< "rlineto"
		<< '\n'
		<< "-" << bin_size_x
		<< " "
		<< "0"
		<< " "
		<< "rlineto"
		<< '\n'
		<< "closepath" 
		<< '\n'
		<< "fill" << '\n'
		<< "stroke" 
		<< '\n'
		<< '\n';
	     }
       
       // if end of file
       if (i == num_graphs-1)
	 {	
	   cout << "showpage" << '\n';
 	 }
       else
 	 {
 	   // maybe we need a new page
	   if (cell_in_page == maps_per_page - 1)
 	     {
 	       page_number++;
 	       cout << "showpage" << '\n';
 	       cout << set_scale << " " << set_scale << " scale" <<'\n';
 	       cout << linewidth << " " << "setlinewidth" << '\n';
 	       cout << "/Helvetica findfont" << '\n';
 	       cout << title_font_size << " scalefont setfont" <<'\n';
 	       cout << title_x_position << " " 
 		    << title_y_position << " moveto" << '\n';
 	       cout << "(" << page_number << "/" << num_pages << "   " << title << ") show" << "\n\n";
 	     }
	 }
  

     }

}


void print_colour_tetrode(int chan_no)
{
  /* print the colour of a tetrode depending on chan_no of first channel*/
  int tet=chan_no/4;
  int col=tet%4;
  if (col==0)
    {
      cout << .0 << " " << .0 << " " << .0  <<" setrgbcolor\n"; 
    }
  if (col==1)
    {
      cout << 1 << " " << .0 << " " << .0  <<" setrgbcolor\n"; 
    }
  if (col==2)
    {
      cout << .0 << " " << 1 << " " << .0  <<" setrgbcolor\n"; 
    }
  if (col==3)
    {
      cout << .0 << " " << .0 << " " << 1  <<" setrgbcolor\n"; 
    }
}

void print_postscript_eeg(int num_channels,
			  int num_samples,
			  short int* data,
			  double start_time,
			  double end_time,
			  string title)
{
  /*print a eeg into a postscript file */
  // organisation of the page
  double page_size_x = 21;
  double page_size_y = 29;
  double x_margin = 1.5; // margin at the left and right of page
  double y_margin = 1.5; // margin at the bottom and top
  double y_space_for_page_title=.5;
  double x_drawing_space=page_size_x-x_margin*2;
  double y_drawing_space=page_size_y-y_margin*2-y_space_for_page_title;
  double linewidth = 0.02;
  //  double increase_per_x_bin;
  double title_x_position = x_margin; 
  double title_y_position = page_size_y-y_margin-y_space_for_page_title/2;
  double title_font_size = .6;
  double set_scale = 72 * 0.39;  // 1 = 1cm
  //int page_number = 1;
  int data_size=num_channels*num_samples; 
  short int max_data=find_max(data_size,data);
  short int min_data=find_min(data_size,data);
  short int data_range=max_data-min_data;
  double x_px_size=x_drawing_space/num_samples;
  double y_px_size=y_drawing_space/data_range;


  // header in file
  cout << "%!PS-Adobe-2.0" << '\n';
  cout << '\n';
  cout << set_scale << " " << set_scale << " scale" <<'\n';
  cout << linewidth << " " << "setlinewidth" << '\n';

  // print the title
   cout << "/Helvetica findfont" << '\n';
  cout << title_font_size << " scalefont setfont" <<'\n';
  cout << title_x_position << " " << title_y_position << " moveto" << '\n';
  cout << "(" << title << ") show" << "\n\n";
  
  cout << .0 << " " << .0 << " " << .0  <<" setrgbcolor\n"; 

  // draw each line
  for (int i = 0; i < num_channels; i++)
    {
      print_colour_tetrode(i);
      for (int j = 0; j < num_samples; j++)
	{
	  if (j==0) // start the path
	    {
	      cout << "newpath\n";
	      cout << x_margin+j*x_px_size << " " 
		   << y_margin+y_drawing_space-data[j*num_channels+i]*y_px_size << " moveto\n";
	    }
	  else
	    {
	      cout << x_margin+j*x_px_size << " " 
		   << y_margin+y_drawing_space-data[j*num_channels+i]*y_px_size << " lineto\n";
	      if (j==num_samples-1)
		{
		  cout << "stroke\n"; 
		}
	    }
	}
    }
   cout << "showpage" << '\n';
}
