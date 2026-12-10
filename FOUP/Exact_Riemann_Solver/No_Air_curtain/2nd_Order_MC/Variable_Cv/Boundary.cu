#include <stdlib.h>
#include <math.h>

__global__ void GPU_Boundary(float *d_p0, float *d_p1, float *d_p2, float *d_p3, float *d_p4, float *d_p5, float *d_p6, float R_dry, float R_v, float dx, float dy, int NX, int NY, int N_CELLS){

	float P_sat, P_v, R_mix;
	float X_WALL = 0.344;
	float X_INLET_1 = 0.444; // INLET 1 hole width = 100 mm; 0.344+0.1=0.444 m
	float X_INLET_2 = 0.759; // INLET 2 hole width = 200 mm; 0.959-0.2=0.759 m
	float X_ME_RIGHT = 0.959;

	float Y_OUTLET_TOP = 0.12;
	float Y_LOWER_WALL = 0.782;
	float Y_UPPER_HOLE = 1.032; // INLET3 hole width = 250 mm; 0.782+0.25=1.032 m

	float T_in = 300.0; // Inlet temperature = 300 K
	float P_out = 101325.0; // Outlet pressure = 1 atm

	int INDEX = blockIdx.x * blockDim.x + threadIdx.x;
	int i = (int)INDEX / (NY+4);
	int j = (int)INDEX - i * (NY+4);
	float X = (i - 1.5) * dx;
	float Y = (j - 1.5) * dy;

	if (INDEX < N_CELLS){
		// RIGHT (X = 1.059 m)
		if (i == 0 && j >= 2 && j < NY + 2){
			int RIGHT_GHOST = (NX+2) * (NY+4) + j;
			int RIGHT_RIGHT_GHOST = (NX+3) * (NY+4) + j;
			int RIGHT_INNER = (NX+1) * (NY+4) + j;
			int RIGHT_RIGHT_INNER = NX * (NY+4) + j;

			if (Y <= Y_OUTLET_TOP){
				//ME BOTTOM, RIGHT OUTLET (Y = 0 ~ 0.12 m)
				d_p1[RIGHT_GHOST] = d_p1[RIGHT_INNER];
				d_p2[RIGHT_GHOST] = d_p2[RIGHT_INNER];
				d_p3[RIGHT_GHOST] = d_p3[RIGHT_INNER];
				d_p4[RIGHT_GHOST] = P_out;
				d_p5[RIGHT_GHOST] = d_p5[RIGHT_INNER];
				R_mix = R_dry * (1.0 - d_p5[RIGHT_GHOST]) + R_v * d_p5[RIGHT_GHOST];
				d_p0[RIGHT_GHOST] = d_p4[RIGHT_GHOST] / (R_mix * d_p3[RIGHT_GHOST]);

				d_p0[RIGHT_RIGHT_GHOST] = d_p0[RIGHT_GHOST];
				d_p1[RIGHT_RIGHT_GHOST] = d_p1[RIGHT_GHOST];
				d_p2[RIGHT_RIGHT_GHOST] = d_p2[RIGHT_GHOST];
				d_p3[RIGHT_RIGHT_GHOST] = d_p3[RIGHT_GHOST];
				d_p4[RIGHT_RIGHT_GHOST] = d_p4[RIGHT_GHOST];
				d_p5[RIGHT_RIGHT_GHOST] = d_p5[RIGHT_GHOST];
			} else{
				// Solid Wall (Above the RIGHT OUTLET)
				d_p0[RIGHT_GHOST] = d_p0[RIGHT_INNER];
				d_p1[RIGHT_GHOST] = -d_p1[RIGHT_INNER];
				d_p2[RIGHT_GHOST] = -d_p2[RIGHT_INNER];
				d_p3[RIGHT_GHOST] = d_p3[RIGHT_INNER];
				d_p4[RIGHT_GHOST] = d_p4[RIGHT_INNER];
				d_p5[RIGHT_GHOST] = d_p5[RIGHT_INNER];

				d_p0[RIGHT_RIGHT_GHOST] = d_p0[RIGHT_RIGHT_INNER];
				d_p1[RIGHT_RIGHT_GHOST] = -d_p1[RIGHT_RIGHT_INNER];
				d_p2[RIGHT_RIGHT_GHOST] = -d_p2[RIGHT_RIGHT_INNER];
				d_p3[RIGHT_RIGHT_GHOST] = d_p3[RIGHT_RIGHT_INNER];
				d_p4[RIGHT_RIGHT_GHOST] = d_p4[RIGHT_RIGHT_INNER];
				d_p5[RIGHT_RIGHT_GHOST] = d_p5[RIGHT_RIGHT_INNER];
			}
		}

		// LEFT (X = 0)
		if (i == 0 && j >= 2 && j < NY + 2){
			int LEFT_GHOST = 1 * (NY+4) + j;
			int LEFT_LEFT_GHOST = 0 * (NY+4) + j;
			int LEFT_INNER = 2 * (NY+4) + j;
			int LEFT_LEFT_INNER = 3 * (NY+4) + j;
/*
			if (Y >= Y_LOWER_WALL && Y <= Y_UPPER_HOLE){
				//FOUP Purge (Y = 0.782 m ~ 1.032 m)
				d_p1[LEFT_GHOST] = 0.031; // Inflow u = Q / (L * H) = (200/(1000*60)) / ((0.43 * 0.25) = 0.031 m/s;
 							  // L: lengeth of Z-dir, H: purge width; Q: flow rate
				d_p2[LEFT_GHOST] = 0.0; // Inflow v = 0.0 m/s
				d_p3[LEFT_GHOST] = T_in;
				d_p4[LEFT_GHOST] = d_p4[LEFT_INNER];
				d_p5[LEFT_GHOST] = 0.0; // Inflow phi = 0;
				R_mix = R_dry * (1.0 - d_p5[LEFT_GHOST]) + R_v * d_p5[LEFT_GHOST];
				d_p0[LEFT_GHOST] = d_p4[LEFT_GHOST] / (R_mix * d_p3[LEFT_GHOST]);

				d_p0[LEFT_LEFT_GHOST] = d_p0[LEFT_GHOST];
				d_p1[LEFT_LEFT_GHOST] = d_p1[LEFT_GHOST];
				d_p2[LEFT_LEFT_GHOST] = d_p2[LEFT_GHOST];
				d_p3[LEFT_LEFT_GHOST] = d_p3[LEFT_GHOST];
				d_p4[LEFT_LEFT_GHOST] = d_p4[LEFT_GHOST];
				d_p5[LEFT_LEFT_GHOST] = d_p5[LEFT_GHOST];
			} else
*/
			if(Y <= Y_OUTLET_TOP){
				//ME BOTTOM, LEFT OUTLET (Y = 0 ~ 0.12 m)
				d_p1[LEFT_GHOST] = d_p1[LEFT_INNER];
				d_p2[LEFT_GHOST] = d_p2[LEFT_INNER];
				d_p3[LEFT_GHOST] = d_p3[LEFT_INNER];
				d_p4[LEFT_GHOST] = P_out;
				d_p5[LEFT_GHOST] = d_p5[LEFT_INNER];
				R_mix = R_dry * (1.0 - d_p5[LEFT_GHOST]) + R_v * d_p5[LEFT_GHOST];
				d_p0[LEFT_GHOST] = d_p4[LEFT_GHOST] / (R_mix * d_p3[LEFT_GHOST]);

				d_p0[LEFT_LEFT_GHOST] = d_p0[LEFT_GHOST];
				d_p1[LEFT_LEFT_GHOST] = d_p1[LEFT_GHOST];
				d_p2[LEFT_LEFT_GHOST] = d_p2[LEFT_GHOST];
				d_p3[LEFT_LEFT_GHOST] = d_p3[LEFT_GHOST];
				d_p4[LEFT_LEFT_GHOST] = d_p4[LEFT_GHOST];
				d_p5[LEFT_LEFT_GHOST] = d_p5[LEFT_GHOST];
			} else{
				// Solid Wall
				d_p0[LEFT_GHOST] = d_p0[LEFT_INNER];
				d_p1[LEFT_GHOST] = -d_p1[LEFT_INNER];
				d_p2[LEFT_GHOST] = -d_p2[LEFT_INNER];
				d_p3[LEFT_GHOST] = d_p3[LEFT_INNER];
				d_p4[LEFT_GHOST] = d_p4[LEFT_INNER];
				d_p5[LEFT_GHOST] = d_p5[LEFT_INNER];

				d_p0[LEFT_LEFT_GHOST] = d_p0[LEFT_LEFT_INNER];
				d_p1[LEFT_LEFT_GHOST] = -d_p1[LEFT_LEFT_INNER];
				d_p2[LEFT_LEFT_GHOST] = -d_p2[LEFT_LEFT_INNER];
				d_p3[LEFT_LEFT_GHOST] = d_p3[LEFT_LEFT_INNER];
				d_p4[LEFT_LEFT_GHOST] = d_p4[LEFT_LEFT_INNER];
				d_p5[LEFT_LEFT_GHOST] = d_p5[LEFT_LEFT_INNER];
			}
		}

		// TOP (Y = 1.67 m)
		if (j == 0 && i >= 2 && i < NX + 2){
			int TOP_GHOST = i * (NY+4) + (NY+2);
			int TOP_TOP_GHOST = i * (NY+4) + (NY+3);
			int TOP_INNER = i * (NY+4) + (NY+1);
			int TOP_TOP_INNER = i * (NY+4) + NY;
			// Inlet 1 (Air curtain) X = 0.344 ~ 0.444 m
			if (X >= X_WALL && X <= X_INLET_1){
				d_p1[TOP_GHOST] = 0.0; // Inlet u = 0.0 m/s
				d_p2[TOP_GHOST] = 0.0; // Inlet v = 0.0 m/s (test for without air certain)
				d_p3[TOP_GHOST] = T_in;
				d_p4[TOP_GHOST] = d_p4[TOP_INNER];
				d_p5[TOP_GHOST] = d_p5[TOP_INNER]; // Inlet phi = 0;
				R_mix = R_dry * (1.0 - d_p5[TOP_GHOST]) + R_v * d_p5[TOP_GHOST];
				d_p0[TOP_GHOST] = d_p4[TOP_GHOST] / (R_mix * d_p3[TOP_GHOST]);

				d_p0[TOP_TOP_GHOST] = d_p0[TOP_GHOST];
				d_p1[TOP_TOP_GHOST] = d_p1[TOP_GHOST];
				d_p2[TOP_TOP_GHOST] = d_p2[TOP_GHOST];
				d_p3[TOP_TOP_GHOST] = d_p3[TOP_GHOST];
				d_p4[TOP_TOP_GHOST] = d_p4[TOP_GHOST];
				d_p5[TOP_TOP_GHOST] = d_p5[TOP_GHOST];
			// Inlet 2 (Moist Air, RH = 30%) X = 0.759 ~ 0.959 m
			} else if(X >= X_INLET_2 && X <= X_ME_RIGHT){
				d_p1[TOP_GHOST] = 0.0; // Inlet u = 0.0 m/s
				d_p2[TOP_GHOST] = -0.5; // Inlet v = -0.5 m/s
				d_p3[TOP_GHOST] = T_in;
				d_p4[TOP_GHOST] = d_p4[TOP_INNER];
				d_p6[TOP_GHOST] = 0.3; // Inlet RH = 30%;
				P_sat = 611.0 * exp((17.27 * (T_in - 273.15)) / ((T_in - 273.15) + 237.3)); // Tetens equation
				P_v = 0.30 * P_sat;
				d_p5[TOP_GHOST] = (0.622 * P_v) / (d_p4[TOP_GHOST] - 0.378 * P_v);
				R_mix = R_dry * (1.0 - d_p5[TOP_GHOST]) + R_v * d_p5[TOP_GHOST];
				d_p0[TOP_GHOST] = d_p4[TOP_GHOST] / (R_mix * d_p3[TOP_GHOST]);

				d_p0[TOP_TOP_GHOST] = d_p0[TOP_GHOST];
				d_p1[TOP_TOP_GHOST] = d_p1[TOP_GHOST];
				d_p2[TOP_TOP_GHOST] = d_p2[TOP_GHOST];
				d_p3[TOP_TOP_GHOST] = d_p3[TOP_GHOST];
				d_p4[TOP_TOP_GHOST] = d_p4[TOP_GHOST];
				d_p5[TOP_TOP_GHOST] = d_p5[TOP_GHOST];
			} else {
				//Solid Wall
				d_p0[TOP_GHOST] = d_p0[TOP_INNER];
				d_p1[TOP_GHOST] = -d_p1[TOP_INNER];
				d_p2[TOP_GHOST] = -d_p2[TOP_INNER];
				d_p3[TOP_GHOST] = d_p3[TOP_INNER];
				d_p4[TOP_GHOST] = d_p4[TOP_INNER];
				d_p5[TOP_GHOST] = d_p5[TOP_INNER];

				d_p0[TOP_TOP_GHOST] = d_p0[TOP_TOP_INNER];
				d_p1[TOP_TOP_GHOST] = -d_p1[TOP_TOP_INNER];
				d_p2[TOP_TOP_GHOST] = -d_p2[TOP_TOP_INNER];
				d_p3[TOP_TOP_GHOST] = d_p3[TOP_TOP_INNER];
				d_p4[TOP_TOP_GHOST] = d_p4[TOP_TOP_INNER];
				d_p5[TOP_TOP_GHOST] = d_p5[TOP_TOP_INNER];
			}
		}
		//BOTTOM (Y = 0) floor
		if (j == 0 && i >= 2 && i < NX + 2){
			int BOTTOM_GHOST = i * (NY+4) + 1;
			int BOTTOM_BOTTOM_GHOST = i * (NY+4) + 0;
			int BOTTOM_INNER = i * (NY+4) + 2;
			int BOTTOM_BOTTOM_INNER = i * (NY+4) + 3;

			d_p0[BOTTOM_GHOST] = d_p0[BOTTOM_INNER];
			d_p1[BOTTOM_GHOST] = -d_p1[BOTTOM_INNER];
			d_p2[BOTTOM_GHOST] = -d_p2[BOTTOM_INNER];
			d_p3[BOTTOM_GHOST] = d_p3[BOTTOM_INNER];
			d_p4[BOTTOM_GHOST] = d_p4[BOTTOM_INNER];
			d_p5[BOTTOM_GHOST] = d_p5[BOTTOM_INNER];

			d_p0[BOTTOM_BOTTOM_GHOST] = d_p0[BOTTOM_BOTTOM_INNER];
			d_p1[BOTTOM_BOTTOM_GHOST] = -d_p1[BOTTOM_BOTTOM_INNER];
			d_p2[BOTTOM_BOTTOM_GHOST] = -d_p2[BOTTOM_BOTTOM_INNER];
			d_p3[BOTTOM_BOTTOM_GHOST] = d_p3[BOTTOM_BOTTOM_INNER];
			d_p4[BOTTOM_BOTTOM_GHOST] = d_p4[BOTTOM_BOTTOM_INNER];
			d_p5[BOTTOM_BOTTOM_GHOST] = d_p5[BOTTOM_BOTTOM_INNER];
		}
		// For 4 corners
		if (INDEX == 0){
			int G_BL, IN_BL, G_TL, IN_TL, G_BR, IN_BR, G_TR, IN_TR;	// G means ghost cells, in means inner cells
			G_BL = 1 * (NY+4) + 1;
			IN_BL = 2 * (NY+4) + 2;
			G_TL = 1 * (NY+4) + (NY+2);
			IN_TL = 2 * (NY+4) + (NY+1);
			G_BR = (NX+2) * (NY+4) + 1;
			IN_BR = (NX+1) * (NY+4) + 2;
			G_TR = (NX+2) * (NY+4) + (NY+2);
			IN_TR = (NX+1) * (NY+4) + (NY+1);

			d_p1[G_BL] = -d_p1[IN_BL];
			d_p2[G_BL] = -d_p2[IN_BL];
			d_p1[G_TL] = -d_p1[IN_TL];
			d_p2[G_TL] = -d_p2[IN_TL];
			d_p1[G_BR] = -d_p1[IN_BR];
			d_p2[G_BR] = -d_p2[IN_BR];
			d_p1[G_TR] = -d_p1[IN_TR];
			d_p2[G_TR] = -d_p2[IN_TR];
		}
	}
}
void Boundary(float *d_p0, float *d_p1, float *d_p2, float *d_p3, float *d_p4, float *d_p5, float *d_p6, float R_dry, float R_v, float dx, float dy, int NX, int NY, int N_CELLS){
	int TPB = 128;
	int GPB = (TPB + N_CELLS - 1) / TPB;
	GPU_Boundary<<<GPB, TPB>>>(d_p0, d_p1, d_p2, d_p3, d_p4, d_p5, d_p6, R_dry, R_v, dx, dy, NX, NY, N_CELLS);
}

