all: GPU CPU
	nvcc -O3 main.o memory.o Initial.o Compute_Cv.o Boundary.o Calc_flux.o Primitive_variable.o compute_T.o -code=sm_120 -arch=compute_120 -o main.exe
GPU:
	nvcc -O3 memory.cu Initial.cu Compute_Cv.cu Boundary.cu Calc_flux.cu Primitive_variable.cu compute_T.cu -dc -code=sm_120 -arch=compute_120
CPU:
	nvcc -O3 main.cu -c
clean:
	rm *.o

