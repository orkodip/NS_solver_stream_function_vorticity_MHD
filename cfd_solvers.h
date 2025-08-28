/*UNIVERSAL HEADER FILE FOR DIFFERENT CFD APPLICATIONS

CREATED BY - ORKODIP MOOKHERJEE (03/02/2017)

CONTENTS

THOMAS' TDMA ALGORITHM WITH BACKWARD SUBSTITUTION


*/
void tdma_bs(int n, float *a, float C[],float *th)
{

//[A] matrix generation from pointer *a

	float A[n][n];	//coeffecient matrix nxn square matrix
	
	for (int i=0;i<n;i++)
		for (int j=0;j<n;j++)
			A[i][j]=*((a+i*n)+j);

//[A] matix generation ends

//TDMA ALGORITHM STARTS

	float B[n][n];	//Modified Coeffecient matrix nxn square matrix
	float D[n]; 	//Modified B matrix is a column matrix
	float Th[n];
	B[0][0]=A[0][0];
	B[0][1]=A[0][1];
	D[0]=C[0];

	for (int i=1;i<n;i++)
	{
		B[i][i]=A[i][i]-A[i][i-1]*A[i-1][i]/B[i-1][i-1];
		if (i<n-1)
			B[i][i+1]=A[i][i+1];
		D[i]=C[i]-A[i][i-1]*D[i-1]/B[i-1][i-1];
	}

	//TDMA ALGORITHM ENDS

	//BACKWARD SUBSTITUTION BEGINS

	Th[n-1]=D[n-1]/B[n-1][n-1];
	for (int i=(n-2);i>=0;i--)
		Th[i]=(D[i]-B[i][i+1]*Th[i+1])/B[i][i];

	//BACKWARD SUBSTITUTION ENDS
	
	//matrix generation from *Th for storing the solution (indirect return of function)
	
	for (int i=0;i<n;i++)
		*(th+i)=Th[i];
	
	//ends

}
