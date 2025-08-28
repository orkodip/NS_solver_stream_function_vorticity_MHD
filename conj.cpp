/*LID DRIVEN CAVITY WITH HEATED BLOCK AT THE LEFT USING STREAM FUNCTION VORTICITY FORMULATION: CONJUGATE HEAT TRANSFER
TESTED FOR REYNOLDS NUMBER UPTO 3200.
BOTH 1ST AND 2ND ORDER UPWIND SCHEME WITH QUICK SCHEME FOR CONVECTIVE-DIFFUSIVE VORTICITY TRANSPORT EQUATION
BOTH 1ST AND 2ND ORDER UPWIND FOR ENERGY EQUATION.
REFER TO Mookherjee and Pramanik:
"Integrated Fluxes in Magneto-Hydrodynamic Mixed Convection in a Cavity Sustained by Conjugate Heat Transfer."
Journal of Heat Transfer 141.11 (2019): 112501*/

#include <iostream>
#include <cmath>
#include <cstdio>
#include <time.h>
#include "cfd_solvers.h"

using namespace std;

const int N=100, M=100, NS=50;	//(N=no of columns, M=no of rows) in the fluid domain, NS=no of columns in the solid domain
const float srf=0.5;	//srf=width of solid domain in terms of cavity width.
int cnt=0, si_cnt=0, en_cnt=0;
class ldc
{
	/*si -> the stream function matrix
	om -> the vorticity matrix
	u -> the x component of velocity
	v -> the y component of velocity
	Th -> the non-dimensional temperature field	*/
	
	float si[M][N], si_prev[M][N], om[M][N], u[M][N], v[M][N], TH[M][N],TH_prev[M][N];	//fluid part
	float THS[M][NS],THS_prev[M][NS];	//solid part
	float THI[M],THI_prev[M];	//interface temperatures
	float dx,dy,dt,bt,dl,Re,Pr,Gr,Ha;	// step sizes, grid aspect ratio, Reynolds Number, Prandlt Number, GRASHOFF NUMBER
	float dxs,bts,c0;	// step sizes, grid aspect ratio for the solid
	float K;	//Ratio of Thermal conductivity of fluid and solid respectively
	float cau,cbu,ccu,cdu,ceu;	//upwind coeffecient for x component of convection term
	float cav,cbv,ccv,cdv,cev;	//upwind coeffecient for y component of convection term
	float A,B,C,D;	//coeffecients of the vorticity transport equation. All Variables are recycled for the coeffecients of the Energy and Pressure Equation.
	double cont;	//value of the divergence(v)
	int en_conv_flag;	//convergence flag for energy equation
	
	public:			
			void ini(float re, float gr, float pr, float ha, float Dt, float del, float k1);	//collect the values of the data members and initialize the si and om values
			void vorticity_eq();	//solve the vorticity equation
			void coeff_trans(int i, int j);		//coeffecients used in the transport equation
			void transport_eq();	//solve the transport equation
			void u_vel();	//solve the x velocity component
			void v_vel();	//solve the y velocity component
			void om_left_bc();	//left boundary condition for vorticity
			void om_bottom_bc();	//bottom boundary condition for vorticity
			void om_right_bc();	//right boundary condition for vorticity
			void om_top_bc();	//top boundary condition for vorticity
			void solver_vel();	//solver algorithm for velocity field
			float div_v();	//converging criteria -> continuity equation			
			void write_vel();	//writing the velocity components
			void coeff_en(int i, int j);	//coeffecients used in the energy equation
			void energy_eq();	//solve the energy equation
			int converge_en();	//convergence check for the energy equation
			void solver_en();	//solver algorithm for the energy equation
			void en_left_bc();	//left boundary condition for energy eq
			void en_top_bc();	//top boundary condition for energy eq
			void en_bottom_bc();	//bottom boundary condition for energy equation
			void write_TH();	//writting the temperature field			
			int converge_si();
			void s_cond();		//solve the 2d heat conduction
			void sf_interface_bc();	//The solid fluid interface boundary condition
			void s_right_bc();	//right boundary condition for the solid block
			void s_bottom_bc();	//bottom boundary condition for the solid block
			void s_top_bc();	//top boundary condition for the solid block
			void solver_cond();	//solver algorithm for the conduction in slab
			int converge_cond();
			void solver_conj();	//solver algorithm for the conjugate heat transfer
			int converge_conj();
};

void ldc :: ini(float re, float gr, float pr, float ha, float Dt, float del, float k1)
{
	Re=re; Gr=gr; Pr=pr; Ha=ha; dl=del;
	K=k1;
	dx=1.0/((float)N-1.0); dy=1.0/((float)M-1.0);	//step-size
	bt=dx/dy;	//grid aspect ratio
	dt=Dt;	
	
	dxs=srf/((float)NS-1.0);	//vertical step-size
	bts=dxs/dy;	//grid aspect ratio
	c0=srf/1.0;
	
	A=0.0; B=0.0; C=0.0; D=0.0; cont=1.0; en_conv_flag=0;

	cout<<"INPUT PARAMETERS"<<endl<<endl;
	cout<<"Re = "<<Re<<", Gr = "<<Gr<<", Pr = "<<Pr<<", Ha = "<<Ha<<", dt = "<<Dt<<", del = "<<dl<<", K = "<<K<<endl<<endl;

	for (int i=0;i<M;i++)	//used to initialize the si and om matrix
	{	
		for (int j=0;j<N;j++)
		{
			si[i][j]=0.0;	//initialize the si matrix to zero. this initialized value at the boundary are taken as bc of dirichlet type.				
			
			if (j==0)
				v[i][0]=-1.0;	//initialize the v matrix with left bc i.e. moving lid
			else
				v[i][j]=0.0;	//initialize the v matrix
			
			u[i][j]=0.0;	//initialize the u matrix
			
			om[i][j]=2.0;	//initialize the om matrix
			
			TH[i][j]=0.0;	//initialize the temperature field as the ambient temperature for fluid
		}
		for (int j=0;j<NS;j++)
			THS[i][j]=0.0;	//initialize the temperature field as the ambient temperature for solid
	}
	
	for (int i=0;i<M;i++)
	{
		THI[i]=0.0;
		THI_prev[i]=0.0;
	}	
		
	om_left_bc();	//initializing the boundaries of the vorticity matrix (om)
	om_bottom_bc();
	om_right_bc();
	om_top_bc();
	
	//initializing the boundary conditions of the Temperature matrix (TH)
	en_top_bc();
	en_left_bc();
	en_bottom_bc();
	
	//initializing the boundary conditions of the Temperature matrix (THS)
	s_bottom_bc();
	s_top_bc();
	s_right_bc();
	
	//initializing the boundary conditions of the Temperature matrix (THI)
	sf_interface_bc();
}

void ldc :: vorticity_eq()
{
	for (int i=0;i<M;i++)
		for (int j=0;j<N;j++)
			si_prev[i][j]=si[i][j];	//storing the previous values for convergence check
	
	
	float b[N-2][N-2]={0.0}, c[N-2]={0.0}, Th[N-2]={0.0};	//Jacobian matrix and coeff matrix
	
	//1st row of the Jacobian matrix
	b[0][0]=-2.0*(1.0+bt*bt);
	b[0][1]=1.0;
	
	for (int i=1;i<N-3;i++)	//generation of the coeff mat i=row !!((SAME FOR EVERY ROW))
	{
		float x[3][2] = { {1.0,(float)i+1},
				   {-2.0*(1.0+bt*bt),(float)i},
				   {1.0,(float)i-1} };			//initialisation of the fdm mat

		for (int flag=0;flag<3;flag++)    //3 terms are there in the fdm equation
			b[i][(int)x[flag][1]]=x[flag][0];		
	}
	
	//last row of the Jacobian matrix
	b[N-3][N-4]=1.0;
	b[N-3][N-3]=-2.0*(1.0+bt*bt);
	
	for (int i=1;i<M-1;i++)	
	{
		for (int j=1;j<N-1;j++)		//generation of the coeff matrix
		{
			if ((j-1)==0)	
				c[j-1]=-bt*bt*(si[i-1][j]+si[i+1][j])-dx*dx*om[i][j]-si[i][0];
				
			else if (j==N-2)
				c[j-1]=-bt*bt*(si[i-1][j]+si[i+1][j])-dx*dx*om[i][j]-si[i][N-1];
				
			else
				c[j-1]=-bt*bt*(si[i-1][j]+si[i+1][j])-dx*dx*om[i][j];
		}		

		tdma_bs(N-2,(float *)b,c,(float *)Th);	//TDMA with Backward substitution present in cfd_solver header file
		//Theta value for the particular row is found out
		for (int j=1;j<N-1;j++)
			si[i][j]=Th[j-1];	//updation of the stream function
	}	
}

void ldc :: u_vel()	//correct
{	
	for (int i=1;i<M-1;i++)	//u is aready prescribed at the boundary
		for (int j=1;j<N-1;j++)	
			u[i][j]=(1.0/(2.0*dy))*(si[i-1][j]-si[i+1][j]);	
}

void ldc :: v_vel()	//correct
{	
	for (int i=1;i<M-1;i++)	//v is aready prescribed at the boundary
		for (int j=1;j<N-1;j++)	
			v[i][j]=(-1.0/(2.0*dx))*(si[i][j+1]-si[i][j-1]);
}

void ldc :: coeff_trans(int i, int j)
{
	float cau=0.0, cbu=0.0, ccu=0.0, cdu=0.0, ceu=0.0;	//upwind scheme coeffecients
	float cav=0.0, cbv=0.0, ccv=0.0, cdv=0.0, cev=0.0;
	
	float qx=0.0, rx=0.0, sx=0.0;	//QUICK scheme coeffecients
	float qy=0.0, ry=0.0, sy=0.0;
	
	float atx=0.0, btx=0.0, ctx=0.0;	//mixed convection coeffecients in the transport equation
	float ptx=0.0, qtx=0.0, rtx=0.0;	//magnetic field coeffecients in the transport equation
	
	A=0.0; B=0.0; C=0.0; D=0.0;	//re-initialization of the variables
	
	if (fabs(u[i][j]*dx*Re)<=2.0)	//central difference schemes
	{
		cau=0.5; cbu=0.0; ccu=-0.5;		
	}
	else
	{
		if ((j<=3)||(i<=3)||(j>=N-3)||(i>=M-3))	//1st order upwind scheme coeffecients
		{
			if (u[i][j]>0.0)
			{
				cau=0.0; cbu=1.0; ccu=-1.0;			
			}
			else
			{
				cau=1.0; cbu=-1.0; ccu=0.0;				
			}
		}
		/*else 	//2nd order upwind
		{
			if (u[i][j]>0.0)
			{
				cau=0.0; cbu=1.5; ccu=-2.0; cdu=0.0; ceu=0.5;
			}
			else
			{
				cau=2.0; cbu=-1.5; ccu=0.0; cdu=-0.5; ceu=0.0;
			}			
		}*/
		else 	//QUICK SCHEME
		{
			if (u[i][j]>0.0)
			{
				cau=0.0; cbu=1.0; ccu=-1.0; cdu=0.0; qx=0.375; rx=-0.625; sx=0.125; ceu=0.125;
			}
			else
			{
				cau=1.0; cbu=-1.0; ccu=0.0; cdu=-0.125; qx=-0.125; rx=0.625; sx=-0.375; ceu=0.0;
			}			
		}		
	}
//-----------------MIXED CONVECTION COEFFECIENTS----------------------------
	if (j==0)	//1st order forward difference
	{
		ctx=0.0; atx=1.0; btx=-1.0;
	}
	else if (j==N-1)	//1st order backward difference
	{
		atx=0.0; btx=1.0; ctx=-1.0;
	}
	else 	//1st order central difference
	{
		btx=0.0; atx=0.5; ctx=-0.5;
	}
//--------------------------------------------------------------------------	
//-----------------MAGNETIC FIELD COEFFECIENTS----------------------------
	if (j==0)	//1st order forward difference
	{
		rtx=0.0; ptx=1.0; qtx=-1.0;
	}
	else if (j==N-1)	//1st order backward difference
	{
		ptx=0.0; qtx=1.0; rtx=-1.0;
	}
	else 	//1st order central difference
	{
		qtx=0.0; ptx=0.5; rtx=-0.5;
	}
//--------------------------------------------------------------------------	
	if (fabs(v[i][j]*dy*Re)<=2.0)	//central difference schemes
	{
		cav=0.5; cbv=0.0; ccv=-0.5;		
	}
	else
	{
		if ((j<=3)||(i<=3)||(j>=N-3)||(i>=M-3))	//1st order upwind scheme coeffecients
		{
			if (v[i][j]>0.0)
			{
				cav=0.0; cbv=1.0; ccv=-1.0;			
			}
			else
			{
				cav=1.0; cbv=-1.0; ccv=0.0;				
			}
		}
		/*else 	//2nd order upwind
		{
			if (v[i][j]>0.0)
			{
				cav=0.0; cbv=1.5; ccv=-2.0; cdv=0.0; cev=0.5;
			}
			else
			{
				cav=2.0; cbv=-1.5; ccv=0.0; cdv=-0.5; cev=0.0;
			}			
		}*/
		else 	//QUICK SCHEME
		{
			if (v[i][j]>0.0)
			{
				cav=0.0; cbv=1.0; ccv=-1.0; cdv=0.0; qy=0.375; ry=-0.625; sy=0.125; cev=0.125;
			}
			else
			{
				cav=1.0; cbv=-1.0; ccv=0.0; cdv=-0.125; qy=-0.125; ry=0.625; sy=-0.375; cev=0.0;
			}			
		}
	}
	
	B=1.0-(ccu*u[i][j]*dx*Re);
	
	D=-2.0*((1.0+bt*bt)+(0.5*dx*dx/dt*Re)+(0.5*cbu*u[i][j]*dx*Re)+(0.5*cbv*bt*bt*v[i][j]*dy*Re));
	
	A=1.0-(u[i][j]*dx*Re*cau);	
	
	//C=(ccv*v[i][j]*dx*Re*bt-bt*bt)*om[i+1][j]+(cav*v[i][j]*dx*Re*bt-bt*bt)*om[i-1][j]-dx*dx/dt*Re*om[i][j];	//only 1st order upwind
	
	//C=-bt*bt*(om[i-1][j]+om[i+1][j])-(dx*dx*Re/dt*om[i][j])+u[i][j]*dx*Re*(cdu*om[i][j+2]+ceu*om[i][j-2])+bt*bt*v[i][j]*dy*Re*(cav*om[i-1][j]+ccv*om[i+1][j]+cdv*om[i-2][j]+cev*om[i+2][j]);	//1st and 2nd order upwind
	
	//C=-bt*bt*(om[i-1][j]+om[i+1][j])-(dx*dx*Re/dt*om[i][j])+u[i][j]*dx*Re*(cdu*om[i][j+2]+qx*om[i][j+1]+rx*om[i][j]+sx*om[i][j-1]+ceu*om[i][j-2])+bt*bt*v[i][j]*dy*Re*(cav*om[i-1][j]+ccv*om[i+1][j]+cdv*om[i-2][j]+qy*om[i-1][j]+ry*om[i][j]+sy*om[i+1][j]+cev*om[i+2][j]);	//1st and 2nd order upwind and QUICK
	
	//C=-bt*bt*(om[i-1][j]+om[i+1][j])-(dx*dx*Re/dt*om[i][j])+u[i][j]*dx*Re*(cdu*om[i][j+2]+qx*om[i][j+1]+rx*om[i][j]+sx*om[i][j-1]+ceu*om[i][j-2])+bt*bt*v[i][j]*dy*Re*(cav*om[i-1][j]+ccv*om[i+1][j]+cdv*om[i-2][j]+qy*om[i-1][j]+ry*om[i][j]+sy*om[i+1][j]+cev*om[i+2][j])-dx*Gr/Re*(atx*TH[i][j+1]+btx*TH[i][j]+ctx*TH[i][j-1]);	//1st and 2nd order upwind and QUICK with mixed convection
	C=-bt*bt*(om[i-1][j]+om[i+1][j])-(dx*dx*Re/dt*om[i][j])+u[i][j]*dx*Re*(cdu*om[i][j+2]+qx*om[i][j+1]+rx*om[i][j]+sx*om[i][j-1]+ceu*om[i][j-2])+bt*bt*v[i][j]*dy*Re*(cav*om[i-1][j]+ccv*om[i+1][j]+cdv*om[i-2][j]+qy*om[i-1][j]+ry*om[i][j]+sy*om[i+1][j]+cev*om[i+2][j])-dx*Gr/Re*(atx*TH[i][j+1]+btx*TH[i][j]+ctx*TH[i][j-1])+dx*Ha*Ha*(ptx*v[i][j+1]+qtx*v[i][j]+rtx*v[i][j-1]);	//1st and 2nd order upwind and QUICK with mixed convection and magnetic field
}

void ldc :: transport_eq()
{
	float b[N-2][N-2]={0.0}, c[N-2]={0.0}, Th[N-2]={0.0};	//Jacobian matrix and coeff matrix
	
	for (int z=1;z<M-1;z++)	//the jacobian matrix changes for every row z=row
	{	
		//1st row of the Jacobian matrix
		coeff_trans(z,1);	
		b[0][0]=D;
		b[0][1]=A;
	
		for (int i=1;i<N-3;i++)	//generation of the coeff mat i=column
		{
			coeff_trans(z,i+1);	
			float x[3][2] = { {A,(float)i+1},
							{D,(float)i},
							{B,(float)i-1} };			//initialisation of the fdm mat

			for (int flag=0;flag<3;flag++)    //3 terms are there in the fdm equation
				b[i][(int)x[flag][1]]=x[flag][0];		
		}
	
		//last row of the Jacobian matrix
		coeff_trans(z,N-2);
		b[N-3][N-4]=B;
		b[N-3][N-3]=D;
	
		for (int j=1;j<N-1;j++)		//generation of the coeff matrix
		{
			if ((j-1)==0)
			{	
				coeff_trans(z,1);
				c[j-1]=C-B*om[z][0];
			}
				
			else if (j==N-2)
			{
				coeff_trans(z,N-2);
				c[j-1]=C-A*om[z][N-1];
			}
				
			else
			{
				coeff_trans(z,j);
				c[j-1]=C;
			}
		}
		tdma_bs(N-2,(float *)b,c,(float *)Th);	//TDMA with Backward substitution present in cfd_solver header file
		//Theta value for the particular row is found out
		for (int j=1;j<N-1;j++)
			om[z][j]=Th[j-1];	//updation of the stream function
	}
}

void ldc :: om_left_bc()
{
	for (int i=1;i<M-1;i++)
		//om[i][0]=(-2.0/(dx*dx))*(si[i][1]);
		om[i][0]=(-2.0/(dx*dx))*(si[i][1]+v[i][0]*dx);
}

void ldc :: om_bottom_bc()
{
	for (int j=1;j<N-1;j++)
		om[M-1][j]=(-2.0/(dy*dy))*(si[M-2][j]);
}

void ldc :: om_right_bc()
{
	for (int i=1;i<M-1;i++)
		om[i][N-1]=(-2.0/(dx*dx))*(si[i][N-2]);
}

void ldc :: om_top_bc()
{	
	for (int j=1;j<N-1;j++)
	{
		//om[0][j]=(-2.0/(dy*dy))*(u[0][j]*dy+si[1][j]);
		om[0][j]=(-2.0/(dy*dy))*si[1][j];
	}
}

float ldc :: div_v()
{
	cont=0.0;	//reinitialization
	float e;
	
	for (int i=1;i<M-1;i++)	//calculation of the continuity value in the inner domain
	{
		for (int j=1;j<N-1;j++)
		{
			e=fabs((u[i][j+1]-u[i][j-1])/(2.0*dx)+(v[i-1][j]-v[i+1][j])/(2.0*dy));
			cout <<e<<endl;
			cont+=e;
		}
	}
	
	return cont;
}

void ldc :: solver_vel()
{	
	//write_vel();	//writting the initial file
	
	cout<<"VELOCITY"<<endl;
	si_cnt=0;
	do
	{
		si_cnt++;	//calculation of the iteration number
		//time+=dt;
		vorticity_eq();
		u_vel();
		v_vel();
		transport_eq();
		
		om_top_bc();
		om_right_bc();	//updating the bc
		om_bottom_bc();
		om_left_bc();	
		
		//cout<<"vel"<<endl;
		//if ((cnt%30)==0)		//write file for every specified iteration step
			//write_vel();	//for unsteady state solution write file here
		
		//cout<<cnt<<endl;		
	}
	while (converge_si());
	
	//write_vel();	//writting the final file
	//cout<<"Total non-dimensional time taken :- "<<time<<endl;
}

int ldc :: converge_si()
{
	float cc=0.0;
	
	for (int i=0;i<M;i++)
		for (int j=1;j<N;j++)
			cc+=fabs(si[i][j]-si_prev[i][j]);
	if (si_cnt%100==0)
		cout<<cc<<endl;
	
	if (cc<=1e-5)
		return 0;
	else
		return 1;
}

void ldc :: write_vel()	
{
	FILE *p;
	p=fopen("plots/vel.dat","w");	//generate temp.dat file
	fprintf (p,"TITLE = \"LID DRIVEN CAVITY\"\n");
	fprintf (p,"VARIABLES = \"X\", \"Y\", \"u\", \"v\", \"si\", \"om\"\n");	
	
	fprintf (p,"ZONE I=%d,J=%d,DATAPACKING=BLOCK\n",N,M);	
		
	float x_mesh=0.0,y_mesh=1.0;	//starting values of X and Y
	
	for (int i=0;i<M;i++)	//print X values
	{
		for (int j=0;j<N;j++)
		{
			fprintf (p," %.4f",x_mesh);
			//x_mesh+=dx;
		}
		x_mesh+=dx;
		fprintf (p,"\n");
	}
	fprintf (p,"\n\n");
	
	for (int i=0;i<M;i++)	//print Y values
	{
		for (int j=0;j<N;j++)
		{
			fprintf (p," %.4f",y_mesh);
			y_mesh-=dy;
		}	
		y_mesh=1.0;
		fprintf (p,"\n");
	}
	fprintf (p,"\n\n");		
	
	for (int j=0;j<N;j++)	//print u vel values
	{
		for (int i=0;i<M;i++)
			fprintf (p," %f",u[i][j]);
			
		fprintf (p,"\n");
	}
	fprintf (p,"\n\n");
	
	for (int j=0;j<N;j++)	//print v vel values
	{
		for (int i=0;i<M;i++)
			fprintf (p," %f",v[i][j]);
			
		fprintf (p,"\n");
	}
	fprintf (p,"\n\n");
	
	for (int j=0;j<N;j++)	//print si values
	{
		for (int i=0;i<M;i++)
			fprintf (p," %f",si[i][j]);
			
		fprintf (p,"\n");
	}
	fprintf (p,"\n\n");
	
	for (int j=0;j<N;j++)	//print om values
	{
		for (int i=0;i<M;i++)
			fprintf (p," %f",om[i][j]);
			
		fprintf (p,"\n");
	}

	fclose(p);	
}

void ldc :: coeff_en(int i, int j)
{
	cau=0.0; cbu=0.0; ccu=0.0;	cdu=0.0;	ceu=0.0;	//INITIALIZATION OF THE VARIABLES
	cav=0.0; cbv=0.0; ccv=0.0;	cdv=0.0;	cev=0.0;
	A=0.0; B=0.0; C=0.0; D=0.0;
	
	float P=u[i][j]*Re*Pr*dx;
	float Q=v[i][j]*Re*Pr*dx*bt;
	
	if (fabs(u[i][j]*dx*Re)<=2.0)	//Central Difference Scheme
	{
		cdu=0.5;	cbu=-0.5;
	}
	else
	{
		if (j<=2.0)	//1st Order Upwind Scheme
		{
			if (u[i][j]>0.0)
			{
				ccu=1.0;	cbu=-1.0;
			}
			else
			{
				ccu=-1.0;	cdu=1.0;
			}
		}
		else	//2nd Order Upwind Scheme
		{
			if (u[i][j]>0.0)
			{
				ccu=1.5;	cbu=-2.0;	cau=0.5;
			}
			else
			{
				ccu=-1.5;	cdu=2.0;	ceu=-0.5;
			}
		}
	}
	
	if (fabs(v[i][j]*dy*Re)<=2.0)	//Central Difference Scheme
	{
		cdv=0.5;	cbv=-0.5;
	}
	else
	{
		if (j<=2.0)	//1st Order Upwind Scheme
		{
			if (v[i][j]>0.0)
			{
				ccv=1.0;	cbv=-1.0;
			}
			else
			{
				ccv=-1.0;	cdv=1.0;
			}
		}
		else	//2nd Order Upwind Scheme
		{
			if (v[i][j]>0.0)
			{
				ccv=1.5;	cbv=-2.0;	cav=0.5;
			}
			else
			{
				ccv=-1.5;	cdv=2.0;	cev=-0.5;
			}
		}
	}
	
	A=1.0-cbu*P;
	B=1.0-cdu*P;
	C=-2.0*(1.0+bt*bt)-Re*Pr*dx*dx/dt-ccu*P-ccv*Q;
	D=-Re*Pr*dx*dx/dt*TH[i][j]-bt*bt*(TH[i+1][j]+TH[i-1][j])+P*(cau*TH[i][j-2]+ceu*TH[i][j+2])+Q*(cav*TH[i+2][j]+cbv*TH[i+1][j]+cdv*TH[i-1][j]+cev*TH[i-2][j])-dl*dx*dx*TH[i][j];	
}

void ldc :: energy_eq()
{
	for (int i=0;i<M;i++)
		for (int j=0;j<N;j++)
			TH_prev[i][j]=TH[i][j];	//storing of the previous values for convergence check
	
	float b[N-2][N-2]={0.0}, c[N-2]={0.0}, Th[N-2]={0.0};	//Jacobian matrix and coeff matrix
	
	for (int z=1;z<M-1;z++)	//the jacobian matrix changes for every row z=row
	{	
		//1st row of the Jacobian matrix
		coeff_en(z,1);	
		b[0][0]=C;
		b[0][1]=B;
	
		for (int i=1;i<N-3;i++)	//generation of the coeff mat i=row
		{
			coeff_en(z,i+1);	
			float x[3][2] = { {B,(float)i+1},	
							{C,(float)i},
							{A,(float)i-1} };			//initialisation of the fdm mat

			for (int flag=0;flag<3;flag++)    //3 terms are there in the fdm equation
				b[i][(int)x[flag][1]]=x[flag][0];		
		}
	
		//last row of the Jacobian matrix
		coeff_en(z,N-2);
		b[N-3][N-4]=A;
		b[N-3][N-3]=C;
	
		for (int j=1;j<N-1;j++)		//generation of the coeff matrix
		{
			if ((j-1)==0)
			{	
				coeff_en(z,1);
				c[j-1]=D-A*TH[z][0];
			}
				
			else if (j==N-2)
			{
				coeff_en(z,N-2);
				c[j-1]=D-B*TH[z][N-1];
			}
				
			else
			{
				coeff_en(z,j);
				c[j-1]=D;
			}
		}
		tdma_bs(N-2,(float *)b,c,(float *)Th);	//TDMA with Backward substitution present in cfd_solver header file
		//Theta value for the particular row is found out
		for (int j=1;j<N-1;j++)
			TH[z][j]=Th[j-1];	//updation of the stream function
	}	
}	
	
int ldc :: converge_en()		
{
	float cc=0.0,criteria;
	
	for (int i=0;i<M;i++)
		for (int j=1;j<N;j++)
			cc+=fabs(TH[i][j]-TH_prev[i][j]);
	if (en_cnt%100==0)
		cout<<cc<<endl;
	
	if (en_conv_flag==1)	//convergence criteria is set dynamically
		criteria=1e-5;
	else
		criteria=5e-3;

	if (cc<criteria)
		return 0;
	else
		return 1;
}	
	
void ldc :: solver_en()
{
	cout<<"ENERGY"<<endl;
	en_cnt=0;
	do
	{
		energy_eq();	//solving the energy equation inside the domain
		
		en_bottom_bc();	//updating the boundary conditions
		en_top_bc();
		sf_interface_bc();
		//en_right_bc();
		//en_left_bc();	
		//cout<<"en"<<endl;
		en_cnt++;
		//cout <<cnt<<endl;		
	}
	while (converge_en());

	if (en_cnt<=100)
		en_conv_flag=1;	//updation of the global convergence flag variable
}	
	
void ldc ::en_top_bc()	//NEUMANN TYPE
{
	for (int j=0;j<N;j++)
			//TH[0][j]=0.0;
			TH[0][j]=TH[1][j];
}	
	
void ldc :: en_left_bc()	//DIRICHLET TYPE
{
	for (int i=1;i<M-1;i++)
			//TH[i][0]=TH[i][1];
			//TH[i][0]=1.0;	//AIDING FLOW, CASE A
			TH[i][0]=0.0;	//OPPOSING FLOW, CASE B
}

void ldc :: en_bottom_bc()	//NEUMANN TYPE
{
	for (int j=0;j<N;j++)
			//TH[M-1][j]=1.0;
			TH[M-1][j]=TH[M-2][j];
}

void ldc :: s_top_bc()	//NEUMANN TYPE
{
	for (int j=1;j<NS;j++)
			THS[0][j]=THS[1][j];
}

void ldc :: s_right_bc()	//DIRICHLET TYPE
{
	for (int i=1;i<M-1;i++)
			//THS[i][NS-1]=0.0;	//AIDING FLOW, CASE A
			THS[i][NS-1]=1.0;	//OPPOSING FLOW, CASE B
}

void ldc :: s_bottom_bc()	//NEUMANN TYPE
{
	for (int j=0;j<NS;j++)
			THS[M-1][j]=THS[M-2][j];
}

void ldc :: sf_interface_bc()
{
	A=K/c0;
	for (int i=0;i<M;i++)
	{
		THS[i][0]=(dxs*TH[i][N-2]+A*dx*THS[i][1])/(A*dx+dxs);
		TH[i][N-1]=THS[i][0];
		THI[i]=TH[i][N-1];	//storing the interface temperatures
	
		//SINCE THE RIGHT BOUNDARY OF FLUID MATRIX IS SAME AS THE LEFT BOUNDARY OF SOLID MATRIX. SO, TH[i][N-1]=THS[i][0]	
	}	
}

void ldc :: s_cond()	//2D HEAT CONDUCTION EQUATION
{
	for (int i=0;i<M;i++)
		for (int j=0;j<NS;j++)
			THS_prev[i][j]=THS[i][j];	//storing of the previous values for convergence check
		
	float b[NS-2][NS-2]={0.0}, c[NS-2]={0.0}, Th[NS-2]={0.0};	//Jacobian matrix and coeff matrix
	
	//1st row of the Jacobian matrix
	b[0][0]=-2.0*(1.0+c0*c0*bts*bts);
	b[0][1]=1.0;
	
	for (int i=1;i<NS-3;i++)	//generation of the coeff mat i=row !!((SAME FOR EVERY ROW))
	{
		float x[3][2] = { {1.0,(float)i+1},
				   {-2.0*(1.0+c0*c0*bts*bts),(float)i},
				   {1.0,(float)i-1} };			//initialisation of the fdm mat

		for (int flag=0;flag<3;flag++)    //3 terms are there in the fdm equation
			b[i][(int)x[flag][1]]=x[flag][0];		
	}
	
	//last row of the Jacobian matrix
	b[NS-3][NS-4]=1.0;
	b[NS-3][NS-3]=-2.0*(1.0+c0*c0*bts*bts);
	
	for (int i=1;i<M-1;i++)	
	{
		for (int j=1;j<NS-1;j++)		//generation of the coeff matrix
		{
			if ((j-1)==0)	
				c[j-1]=-c0*c0*bts*bts*(THS[i-1][j]+THS[i+1][j])-THS[i][0];
				
			else if (j==NS-2)
				c[j-1]=-c0*c0*bts*bts*(THS[i-1][j]+THS[i+1][j])-THS[i][NS-1];
				
			else
				c[j-1]=-c0*c0*bts*bts*(THS[i-1][j]+THS[i+1][j]);
		}		

		tdma_bs(NS-2,(float *)b,c,(float *)Th);	//TDMA with Backward substitution present in cfd_solver header file
		//Theta value for the particular row is found out
		for (int j=1;j<NS-1;j++)
			THS[i][j]=Th[j-1];	//updation of the Theta solid
	}
}

int ldc :: converge_cond()
{
	float cc=0.0;
	
	for (int i=0;i<M;i++)
		for (int j=1;j<NS;j++)
			cc+=fabs(THS[i][j]-THS_prev[i][j]);
	
	//cout<<cc<<endl;
	
	if (cc<=1e-5)
		return 0;
	else
		return 1;
}

void ldc :: solver_cond()
{
	cout<<"CONDUCTION"<<endl;
	//int cnt=0;
		
	do
	{
		s_cond();	//solving the energy equation inside the domain
		
		s_bottom_bc();
		s_top_bc();
		sf_interface_bc();
		
		//cnt++;
		//cout <<cnt<<endl;		
	}
	while (converge_cond());
}


void ldc :: solver_conj()
{
	do
	{
		cnt++;
		//cout <<cnt<<endl;
		
		solver_cond();
		solver_vel();
		solver_en();		
	}
	while (converge_conj());	
}

int ldc :: converge_conj()
{
	float cc=0.0;
	
	for (int j=1;j<NS;j++)
	{
		cc+=fabs(THI[j]-THI_prev[j]);
		THI_prev[j]=THI[j];	//updating the THI_prev values simultaneously
	}
	if ((cnt%30)==0)
		cout<<cc<<endl;
	
	if (cc<=1e-5)
		return 0;
	else
		return 1;
}

void ldc :: write_TH()
{	
	FILE *p;
	p=fopen("plots/temp.dat","w");	//generate temp.dat file
	fprintf (p,"TITLE = \"LID DRIVEN CAVITY\"\n");
	fprintf (p,"VARIABLES = \"X\", \"Y\", \"Theta\"\n");
	
	fprintf (p,"ZONE I=%d,J=%d,DATAPACKING=BLOCK\n",M,(N+NS-1));
		
	float x_mesh=0.0,y_mesh=0.0;	//starting values of X and Y
	
	for (int i=0;i<N-1;i++)	//print X values
	{
		for (int j=0;j<M;j++)
			fprintf (p," %.4f",x_mesh);
			
		x_mesh+=dx;
		fprintf (p,"\n");
	}
	for (int i=0;i<NS;i++)	//print X values
	{
		for (int j=0;j<M;j++)
			fprintf (p," %.4f",x_mesh);
			
		x_mesh+=dxs;
		fprintf (p,"\n");
	}
	
	fprintf (p,"\n\n");
	
	for (int i=0;i<(N+NS-1);i++)	//print Y values
	{
		for (int j=0;j<M;j++)
		{
			fprintf (p," %.4f",y_mesh);
			y_mesh+=dy;
		}		
		y_mesh=0.0;
		fprintf (p,"\n");
	}
	fprintf (p,"\n\n");		
	
	for (int j=0;j<N;j++)	//print theta values
	{
		for (int i=M-1;i>=0;i--)
			fprintf (p," %f",TH[i][j]);	
		
		fprintf (p,"\n");
	}
	for (int j=1;j<NS;j++)	//print theta values
	{
		for (int i=M-1;i>=0;i--)
			fprintf (p," %f",THS[i][j]);	
		
		fprintf (p,"\n");
	}
	
	fclose(p);
}	

int main ()
{	
	clock_t start = clock();
	
	ldc ms;
	
	ms.ini(300.0,9e4,0.71,50.0,0.01,0.0,20.0);	//initialize the matrices
	//(float re, float gr, float pr, float ha, float Dt, float del, float k1);
	
	ms.solver_conj();
	
	ms.write_vel();
	ms.write_TH();
	
	cout<<"END OF SIMULATION"<<endl;
	
	clock_t end = clock();

	FILE *p;
	p=fopen("post/time.dat","w");	//generate time.dat file
	fprintf(p,"\nElapsed Time : %f seconds\n", (double)(end - start) / CLOCKS_PER_SEC);
	fclose(p);
	
	return(0);
}
