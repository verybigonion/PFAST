/**************************************************************************
Doing conventional full-waveform inversion (FWI) and frequency controllable
envelope inversion (FCEI) in the hybrid time-frequency domain.

Using 2-order acoustic wave equation

Adding variable Geometry

Author: Zhaoqi Gao
Date: 2024-04-25
**************************************************************************/
#include 	"FCEI2D_hybrid.h"
#include 	"Net.h"
#include	<mpi.h>
#include	<cuda_runtime.h>

using namespace std;

// Error handling macros
#define MPI_CHECK(call) \
	if((call) != MPI_SUCCESS) { \
	cerr << "MPI error calling \""#call"\"\n"; \
	my_abort(-1); }

// Host code
int main(int argc, char *argv[])
{
	// Initialize MPI state
	MPI_CHECK(MPI_Init(&argc, &argv));
	
	int num_gpus = 0;	// number of CUDA GPUs

	// determine the number of CUDA capable GPUs
	cudaGetDeviceCount(&num_gpus);
	if (num_gpus < 1)
	{
		printf("no CUDA capable devices were detected\n");
		return 1;
	}

	int len = 0;
	char name[MPI_MAX_PROCESSOR_NAME];

	// Get our MPI node number and node count
	int commSize, commRank;
	MPI_CHECK(MPI_Comm_size(MPI_COMM_WORLD, &commSize));
	MPI_CHECK(MPI_Comm_rank(MPI_COMM_WORLD, &commRank));

	// Get the host name
	MPI_CHECK( MPI_Get_processor_name(name, &len) );

	if (commRank == 0)
	{
		// display GPU configuration
		printf("number of CUDA devices:\t%d\n", num_gpus);
	}

	int gpu_id = -1;

	int commSize_each = commSize / N_host;
	cudaSetDevice((int)(commRank % commSize_each) + 0);
	cudaGetDevice(&gpu_id);

	cout << "I am the " << commRank << "th thread of " << commSize << " threads on the " << gpu_id  << "th GPU of "<< name << endl; 

	char *ParFile;
	ParFile = argv[1];

	char Vp_t[255];
	char Vp_i[255];
	char Den[255];
	char Besta[255];
	char Wavelet[255];
	char Uobs[255];
	char InvVp[255];
	char Geometry[255];

	// variables
	AFDPU2D *Pa;
	Pa = new AFDPU2D[1];
	memset((void *)Pa, 0, sizeof(AFDPU2D));

	// inversion parameters
	IP *ip;
	ip = new IP[1];
	memset((void *)ip, 0, sizeof(IP));

	// GPU variables
	GPUVs *Vars;
	Vars = new GPUVs[1];
	memset((void *)Vars,	0,	sizeof(GPUVs));

	ReadPars(Pa, 
			ip, 
			ParFile,
			Vp_t, 
			Vp_i, 
			Den,	
			Besta, 
			Wavelet, 
			Uobs,
			Geometry, 
			InvVp);

	cout << "ip->_Inversion_Mode_ = " << ip->_Inversion_Mode_ << endl;

	uint nnx = Pa->Nx + 2 * Pa->PMLx;
	uint nnz = Pa->Nz + 2 * Pa->PMLz;
	uint size_pml = nnz * nnx;
	uint size_inner = Pa->Nz * Pa->Nx;

	if (ip->_READ_OBSERVED_DATA_ == 1)
	{
		// determine the sampling interval of the observed data
		GetObsInfo(Uobs, &ip->Nt_obs, &ip->dt_obs);
		
		ip->dt_ratio 	=	(int)(ip->dt_obs / Pa->dt + 0.5f);
		Pa->Nt 			=	ip->Nt_obs * ip->dt_ratio;
	}
	else
	{
		ip->Nt_obs 		=	Pa->Nt / ip->dt_ratio;
		ip->dt_obs 		=	Pa->dt * ip->dt_ratio;
	}

	ip->Alpha = 0.0f;

	ip->TrueVp = new float[size_inner];		
	memset((void *)ip->TrueVp, 0, sizeof(float) * size_inner);

	ip->TrueDen = new float[size_inner];		
	memset((void *)ip->TrueDen, 0, sizeof(float) * size_inner);

	ip->CurrVp = new float[size_inner];
	memset((void *)ip->CurrVp, 0, sizeof(float) * size_inner);

	ip->GradVp = new float[size_inner];
	memset((void *)ip->GradVp, 0, sizeof(float) * size_inner);

	if (ip->IterN > 0)
	{
		ip->ObjIter = new float[ip->IterN];
		memset((void *)ip->ObjIter, 0, sizeof(float) * ip->IterN);
	}

	ip->St = new shot[ip->ShotN];
	memset((void *)ip->St, 0, ip->ShotN * sizeof(shot));

	// shot information
	ReadShotInformation(Geometry,
		*Pa,
		ip);

	for (uint is = 0; is < ip->ShotN; is++)
	{
		// determine the grid
		DetermineGrid_shot(*Pa, ip, is);
	}
	
	if (ip->_READ_OBSERVED_DATA_ == 0)
	{
		ReadData(Vp_t, ip->TrueVp, 0);
	}

	ReadData(Vp_i, ip->CurrVp, 0);

	//ReadData(Den, Den_inner, 0);
	for (int iz = 0; iz < Pa->Nz; iz++)
	{
		for (int ix = 0; ix < Pa->Nx; ix++)
		{
			ip->TrueDen[iz * Pa->Nx + ix] = 1.0f;
			//ip->TrueVp[iz * Pa->Nx + ix] = 1500.0f;
		}
	}

	Vars->NshotNode = ip->ShotN / commSize;

	if (ip->ShotN % commSize)
	{
		if (commRank == commSize - 1)
		{
			Vars->NshotNode = ip->ShotN - (commSize - 1) * (ip->ShotN / commSize);
		}
	}
	Vars->Startshot = (ip->ShotN / commSize) * commRank;

	//Vars->NshotNode = 60;
	//Vars->Startshot = 0 + 60 * commRank;

	// malloc memory to save shot gathers
	for (int is = Vars->Startshot; is < Vars->Startshot + Vars->NshotNode; is++)
	{
		ip->St[is].Obs  	=	new float[ip->St[is].rn * ip->Nt_obs];
		ip->St[is].Cal  	=	new float[ip->St[is].rn * ip->Nt_obs];
		ip->St[is].Res  	=	new float[ip->St[is].rn * ip->Nt_obs];

		memset((void *)ip->St[is].Obs, 0, sizeof(float) * ip->St[is].rn * ip->Nt_obs);
		memset((void *)ip->St[is].Cal, 0, sizeof(float) * ip->St[is].rn * ip->Nt_obs);
		memset((void *)ip->St[is].Res, 0, sizeof(float) * ip->St[is].rn * ip->Nt_obs);
	}

	if (ip->_Inversion_Mode_ == 1 || ip->_Inversion_Mode_ == 3)
	{
		Vars->Nts = ip->Nt_obs / 2;

		cout << "Nts = " << Vars->Nts << endl;

		Vars->offset = new uint[Vars->Nts];
		memset((void *)Vars->offset,
		 	0, 
		 	sizeof(uint) * Vars->Nts);

		for (uint n = 0; n < Vars->Nts; n++)
		{
			*(Vars->offset + n) = n;
		}

		Vars->a_n = new float[Vars->Nts];
		memset((void *)Vars->a_n,
		 	0, 
		 	sizeof(float) * Vars->Nts);

		/*
		FILE *fp_dt;
		fp_dt = fopen(Besta, "rb");
		if (fp_dt == NULL)
		{
			printf("File Don't Exit!");
		}
		else
		{
			fseek(fp_dt, 0, 0);
			for (int it = 0; it < Vars->Nts; it++)
			{
				fread(&Vars->a_n[it],
						sizeof(float),
						1, 
						fp_dt);
			}

		}
		*/

		ReadData(Besta, Vars->a_n, 1);
	}

	// malloc memory to save objective function and gradient
	float *ObjValue, *h_Grad;
	ObjValue = new float[1];
	memset((void *)ObjValue, 0, sizeof(float));
	h_Grad = new float[Pa->Nz * Pa->Nx];
	memset((void *)h_Grad, 0, sizeof(float) * Pa->Nz * Pa->Nx);

	float e = 12.0f;

	if(commRank == 0)	// Are we the root node?
	{
		cout << "********************************************************************************************" << endl;
	 	if (ip->_Inversion_Mode_ == 1)
	 	{
			cout << "Doing FCEI in the hybrid T-F domain ..." << endl;
	 	}
		else if (ip->_Inversion_Mode_ == 2)
		{
			cout << "Doing Source independent FWI in the hybrid T-F domain ..." << endl;
		}
		else if (ip->_Inversion_Mode_ == 0)
		{
			cout << "Doing FWI in the hybrid T-F domain ..." << endl;
		}
		else if (ip->_Inversion_Mode_ == 3)
		{
			cout << "Doing Source independent FCEI in the hybrid T-F domain ..." << endl;
		}
		else
		{
			cout << "Wrong inversion model ..." << endl;
		}

		cout << "The whole process is running on " << commSize << " nodes" << endl;
		cout << "Parameters of Inversion are as follows:" << endl;
		cout << "\tNx = " << Pa->Nx << endl;
		cout << "\tNz = " << Pa->Nz << endl;
		cout << "\tdx = " << Pa->dx << " m" << endl;
		cout << "\tdz = " << Pa->dz << " m" << endl;
		cout << "\tNt = " << Pa->Nt << endl;
		cout << "\tdt = " << Pa->dt << " s" << endl;
		cout << "\tNpml = " << Pa->PMLx << endl;
 		if (ip->_LOAD_WAVELET_ == 0)
			cout << "\tf0 = " << Pa->f0 << " Hz"<< endl;
		cout << "\tNshot = " << ip->ShotN << endl;
		cout << "\tIteration number = " << ip->IterN << endl;
		cout << "\tUsing " << ip->FreqN << " frequencies" << endl;
		cout << "\tf_min = " << (ip->StartFreq / 2.0f / PI) << "Hz" << endl;
		cout << "\tf_int = " << (ip->StepFreq / 2.0f / PI) << "Hz" << endl;
		cout << "\tf_max = " << ((ip->StartFreq + (ip->FreqN - 1) * ip->StepFreq) / (2.0f * PI)) << "Hz" << endl;
		//cout << "---------------------------------------------------------" << endl;
		if (ip->_LOAD_WAVELET_ == 1)
			cout << "\tReading the wavelet from sgy" << endl;
		if (ip->_READ_OBSERVED_DATA_ == 1)
		{
			cout << "\tRead observed data from sgy file" << endl;
			cout << "\tUobs: " << Uobs << endl;
		}
		cout << "\tThe initial model -> " << Vp_i << endl;
		cout << "********************************************************************************************" << endl;
	}

	float *Grad = NULL;
	float *OBJv = NULL;
	float *SumResFenzi = NULL;
	float *SumResFenmu = NULL;
	float *Alpha_Fenzi = NULL;
	float *Alpha_Fenmu = NULL;

	if (commRank == 0)
	{
		Grad = new float[commSize * Pa->Nz * Pa->Nx];
		OBJv = new float[commSize];
		SumResFenzi = new float[commSize];
		SumResFenmu = new float[commSize];
		Alpha_Fenmu = new float[1];
		Alpha_Fenzi = new float[1];
	}

	int *recvcounts2, *displs2;
	int *recvcounts3, *displs3;
	int *recvcounts4, *displs4;
	recvcounts2 = new int[commSize];
	displs2 = new int[commSize];
	recvcounts3 = new int[commSize];
	displs3 = new int[commSize];
	recvcounts4 = new int[commSize];
	displs4 = new int[commSize];

	for (int n = 0; n < commSize; n++)
	{
		recvcounts2[n] = Pa->Nz * Pa->Nx;
		displs2[n] = n * Pa->Nz * Pa->Nx;
		recvcounts3[n] = 1;
		displs3[n] = n * 1;
	}

	// malloc the varibales on the host
	MallocDeviceVariables_General(*Pa, ip, Vars);

	MPI_Barrier(MPI_COMM_WORLD);

	// Read the wavelet or not
	if (ip->_LOAD_WAVELET_ == 1)
	{
		ReadData(Wavelet, Vars->Wavedata, 1);
	}

	// Timer
	double starttime, endtime;

	if (ip->_READ_OBSERVED_DATA_ == 0)
	{
		if (commRank == 0)
		{
			cout << "\tCalculating the observed wavefield..." << endl;
		}

		starttime = MPI_Wtime();

		// On each node, run the forward modeling
		CalWF(*Pa, ip, Vars);

		endtime = MPI_Wtime();

		if (commRank == 0)
		{
			cout << "\tCalculating the observed wave field used:\t" << 
				endtime - starttime << "s" << endl;
		}

		MPI_Barrier(MPI_COMM_WORLD);
	}
	else
	{
		if (commRank == 0)
		{
			cout << "\tReading observed data from sgy..." << endl;
		}

		starttime = MPI_Wtime();

		int tmp_trace = 0;

		for (uint is = 0; is < Vars->Startshot; is++)
		{
			tmp_trace += ip->St[is].rn;
		}
		
		// On each node, read sgy data
		for (uint is = Vars->Startshot; is < Vars->Startshot + Vars->NshotNode; is++)
		{
			ReadDataPart(Uobs,
					ip->St[is].Obs, 
					1,
					(int)ip->St[is].rn,
					tmp_trace);

			tmp_trace += ip->St[is].rn;
		}

		MPI_Barrier(MPI_COMM_WORLD);
	}

	// velocity model
	Model *model = new Model;
	
	model->Nz = Pa->Nz;
	model->Nx = Pa->Nx;
	model->vel = new float[model->Nz * model->Nx]; memset((void *)model->vel, 0, sizeof(float)*model->Nz * model->Nx);
	model->grad = new float[model->Nz * model->Nx]; memset((void *)model->grad, 0, sizeof(float)*model->Nz * model->Nx);

	model->vel_tensor = torch::from_blob(model->vel,
                     {Pa->Nz, Pa->Nx},
                     torch::TensorOptions().dtype(torch::kFloat32))
                     .clone()
                     .set_requires_grad(true);

   	/*
    // Initialize
	torch::manual_seed(0);

    torch::Device device(
        torch::cuda::is_available() ?
        torch::kCUDA :
        torch::kCPU
    );*/

    //////////////////////////////////////////////////////////
    // INR
    //////////////////////////////////////////////////////////
    //std::vector<int> neuron =    {2,256,256,256,128,1};

    /*IRN vel_net(
        neuron,
        30.0,
        0.2,
        true,
        false,
        true,
        "sine");*/

    /*IRN_fr vel_net(
        neuron,   // 网络结构
        30.0,     // omega_0
        0.0,      // freq_start
        0.25,     // freq_step
        48,       // freq_num
        4,        // phi_num
        0.1,      // alpha
        0.2,      // dropout prob
        false,    // dropout_flag
        true,     // outermost_linear
        "sine");  // activation*/
        

    //vel_net->to(device);

    //////////////////////////////////////////////////////////
    // velocity model
    //////////////////////////////////////////////////////////
    /*INRVelocityModel velmodel(
        Pa->Nx,
        Pa->Nz,
        Pa->dz,
        vel_net,
        device);*/

    /*INR_frVelocityModel velmodel(
        Pa->Nx,
        Pa->Nz,
        Pa->dz,
        vel_net,
        device);*/

    //////////////////////////////////////////////////////////
    // optimizer
    //////////////////////////////////////////////////////////
    /*torch::optim::Adam optimizer(
        vel_net->parameters(),
        torch::optim::AdamOptions(1e-4)
    );*/

    torch::optim::Adam optimizer({model->vel_tensor}, torch::optim::AdamOptions(10));
	//torch::optim::LBFGS optimizer({model->vel_tensor}, torch::optim::LBFGSOptions(5).max_iter(1).history_size(10));

	//auto vmodel_lf = torch::from_blob(ip->CurrVp, {Pa->Nz, Pa->Nx}, torch::TensorOptions().dtype(torch::kFloat32)).clone().to(device);  // clone 避免原始内存被释放问题

    // doing iterations
	for (uint In = 0; In < ip->IterN; In++)
	{
		if (commRank == 0)
		{
			starttime = MPI_Wtime();
			cout << "\n" << "\tCurrent doing the " << In << "th iteration" << endl;
		}

		/*
		// Initialize velocity model
		auto vel_tmp =  velmodel.forward();
		auto velocity = vel_tmp * 0.4f * 1000 + vmodel_lf;

		// clamp
		velocity.clamp_(1486,4500);
		velocity.slice(0, 0, ip->SurfaceLayer).fill_(1486.0f);

		//////////////////////////////////////////////////////
		// 传给CUDA求解器
		////////////////////////////////////////////////////////
		auto vel_cpu = velocity.detach().cpu();
		float* vel_ptr = vel_cpu.data_ptr<float>();*/

		memcpy(ip->CurrVp, vel_ptr, sizeof(float) * Pa->Nz * Pa->Nx);

		// Dispatch a portion of the input data to each node
		MPI_CHECK( MPI_Bcast(ip->CurrVp,
			Pa->Nz * Pa->Nx,
			MPI_FLOAT,
			0,
			MPI_COMM_WORLD) );

		memset((void *)ObjValue, 0, sizeof(float));
		memset((void *)h_Grad, 0, sizeof(float) * Pa->Nz * Pa->Nx);

		//starttime = MPI_Wtime();

		// On each node, calculate the gradient
		CalGrad(*Pa,
			ip,
			Vars,
			In,
			ObjValue,
			h_Grad);

		//endtime = MPI_Wtime();

		if (commRank == 0)
		{
			//cout << "\tFinished calculating the gradient." << endl;
		}

		MPI_Barrier(MPI_COMM_WORLD);

		if(commRank == 0)
		{
			memset((void *)Grad, 0, commSize * Pa->Nz * Pa->Nx * sizeof(float));
			memset((void *)OBJv, 0, commSize * sizeof(float));
			memset((void *)SumResFenzi, 0, commSize * sizeof(float));
			memset((void *)SumResFenmu, 0, commSize * sizeof(float));
			*Alpha_Fenmu = 0.0f;
			*Alpha_Fenzi = 0.0f;
		}

		MPI_CHECK(MPI_Gatherv(h_Grad, 
			Pa->Nz * Pa->Nx,
			MPI_FLOAT,
			Grad,
			recvcounts2,
			displs2,
			MPI_FLOAT,
			0,
			MPI_COMM_WORLD));

		MPI_CHECK(MPI_Gatherv(ObjValue, 
			1,
			MPI_FLOAT,
			OBJv,
			recvcounts3,
			displs3,
			MPI_FLOAT,
			0,
			MPI_COMM_WORLD));

		// calculate final gradient
		if(commRank == 0)
		{
			memset((void *)ip->GradVp, 0, Pa->Nx * Pa->Nz * sizeof(float));

			for (uint n = 0; n < Pa->Nz; n++)
			{
				for (uint m = 0; m < Pa->Nx; m++)
				{
					for (int l = 0; l < commSize; l++)
					{
						ip->GradVp[n * Pa->Nx + m] += Grad[l * Pa->Nz * Pa->Nx + n * Pa->Nx + m]; 
					}
				}
			}
			for (int l = 0; l < commSize; l++)
			{
				ip->ObjIter[In] += OBJv[l];
			}

			// post process gradient 
			GradPostProcess(*Pa, ip, Vars);

		}

		/*
		// use LibTorch to optimize velocity model
		*/

		
		if (commRank == 0)
		{
			// copy the current vel to model->vel
			memcpy(model->vel, ip->CurrVp, sizeof(float) * Pa->Nx * Pa->Nz);
			memcpy(model->grad, ip->GradVp, sizeof(float) * Pa->Nx * Pa->Nz);

			// update model->vel_tensor
			memcpy(model->vel_tensor.data_ptr<float>(),       model->vel,       sizeof(float)*Pa->Nx * Pa->Nz);
			
			// optimizer
			optimize_adam(model, &optimizer);
			//optimize_lbfgs(model, &optimizer);

			model->vel_tensor.data().clamp_(1486,4790);

			// update velocity
			tensor_to_float(model);

			memcpy(ip->CurrVp, model->vel, sizeof(float) * Pa->Nx * Pa->Nz);
		}
		
		
		/*
		if (commRank == 0)
		{
			optimizer.zero_grad();

			// TV 
			// loss
			auto tv_loss_a = tv_loss_vel(velocity);

			// 计算 TV gradient
			auto grads = torch::autograd::grad(
			                {tv_loss_a},   // outputs
			                {velocity},        // inputs
			                {},            // grad_outputs
			                true,          // retain_graph
			                true           // create_graph
			            );

			auto grad_tv = grads[0];

			cout << "grad_tv max = " << grad_tv.max().item<float>() << endl;

			// grad_tensor, GPU tensor
		    auto grad_tensor =
		        torch::from_blob(
		            ip->GradVp,          // float*, ∂L/∂v
		            {Pa->Nz, Pa->Nx},
		            torch::TensorOptions().dtype(torch::kFloat32)
		        ).to(device).clone();      // clone 避免原始指针被释放问题

		    grad_tensor = grad_tensor + 1.0e-6*grad_tv * 0.05;

		    // backward
		    velocity.backward(grad_tensor);

		    // update INR parameters
		    optimizer.step();
		}*/

		/*
		MPI_Barrier(MPI_COMM_WORLD);

		// Dispatch a portion of the input data to each node
		MPI_CHECK(MPI_Bcast(ip->GradVp,
			Pa->Nz * Pa->Nx,
			MPI_FLOAT,
			0,
			MPI_COMM_WORLD));

		//starttime = MPI_Wtime();

		// calculate the step length
		CalStepLength(*Pa,
			ip,
			Vars,
			e);

		//endtime = MPI_Wtime();

		if (commRank == 0)
		{
			cout << "\tFinished calculating the step length." << endl;
		}

		MPI_Barrier(MPI_COMM_WORLD);

		MPI_CHECK(MPI_Gatherv(Vars->h_SumFenzi, 
			1,
			MPI_FLOAT,
			SumResFenzi,
			recvcounts3,
			displs3,
			MPI_FLOAT,
			0,
			MPI_COMM_WORLD));

		MPI_CHECK(MPI_Gatherv(Vars->h_SumFenmu, 
			1,
			MPI_FLOAT,
			SumResFenmu,
			recvcounts3,
			displs3,
			MPI_FLOAT,
			0,
			MPI_COMM_WORLD));

		// node 0
		if(commRank == 0)
		{
			for (int l = 0; l < commSize; l++)
			{
				*Alpha_Fenzi += SumResFenzi[l];
				*Alpha_Fenmu += SumResFenmu[l];
			}
			ip->Alpha = (*Alpha_Fenzi / *Alpha_Fenmu) * e;
			ip->Alpha = max(50.0f, ip->Alpha);
			ip->Alpha = min(200.0f, ip->Alpha);
		}
		*/
		//ip->Alpha = 50.0f;

		if(commRank == 0)
		{
			cout << "\tObjective function value:\t" << ip->ObjIter[In] << endl;
			//cout << "\tStep length:\t" << ip->Alpha << endl;
			//PreProcess(*Pa, ip, Vars);
			endtime = MPI_Wtime();
			cout << "\tThe " << In << "th iteration used " << endtime - starttime << "s" << endl;
		}

		// Output data of the current iteration
		if(commRank == 0 && In % 20 == 0 && 1)
		{
			cout << "\tWriting the velocity of the current iteration to .sgy..." << endl;
			
			char File_CurrVp[255];

			sprintf(File_CurrVp, 
				"../data/InvertedVp_linear_adam_BP_FRIFCEI_FR_It%d_tv0.05_Nf48.sgy", In+0);
			
			float *Vp_out;
			Vp_out = new float[Pa->Nz * Pa->Nx];
			memset((void *)Vp_out, 0 ,sizeof(float) * Pa->Nz * Pa->Nx);
			memcpy((void *)Vp_out, ip->CurrVp, sizeof(float) * Pa->Nz * Pa->Nx);
			
			WriteData(File_CurrVp, 
					(usht)Pa->Nz, 
					(int)Pa->Nx, 
					(usht)(Pa->dz * 1000), 
					Vp_out, 
					0);
			
			delete []Vp_out;
		}
	}

	MPI_Barrier(MPI_COMM_WORLD);

	MPI_CHECK(MPI_Finalize());

	// write the shotgathers to sgy
	if (commRank == 0)
	{
		/*cout << "\tWriting the shotgathers to .sgy" << endl;

		char TrueSg[255];
		char CurrSg[255];
		char ResSg[255];

		sprintf(TrueSg, "../Data/Output/TrueSG.sgy");
		sprintf(CurrSg, "../Data/Output/CurrSG.sgy");
		sprintf(ResSg, "../Data/Output/ResSG.sgy");

		WriteData(TrueSg, (usht)Pa->Nt, (int)(ip->St[0].rn), (usht)(Pa->dt * 1000000), sgs_t, 1);
		WriteData(CurrSg, (usht)Pa->Nt, (int)ip->St[0].rn, (usht)(Pa->dt * 1000000), sgs_c, 1);
		WriteData(ResSg, (usht)Pa->Nt, (int)ip->St[0].rn, (usht)(Pa->dt * 1000000), sgs_r, 1);*/

	}

	if (commRank == 0&&0)
	{
		cout << "\tWriting the shotgathers to .sgy" << endl;

		char TrueSg[255];
		char CurrSg[255];
		char ResSg[255];


		int Rn_all = 0;

		/*for (int is = 0; is < ip->ShotN; is++)
		{
			Rn_all += ip->St[is].rn;
		}*/

		for (int is = Vars->Startshot; is < Vars->Startshot + Vars->NshotNode; is++)
		{
			Rn_all += ip->St[is].rn;
		}

		float *UobsAll;
		UobsAll = new float[Rn_all * ip->Nt_obs];
		memset((void *)UobsAll, 0, sizeof(float) * Rn_all * ip->Nt_obs);

		// true shot gather
		int trace_tmp = 0;
		memset((void *)UobsAll, 0, sizeof(float) * Rn_all * ip->Nt_obs);
		
		for (int is = Vars->Startshot; is < Vars->Startshot + Vars->NshotNode; is++)
		{
			//cout << "ip->St[is].Obs[5000] = " << ip->St[is].Obs[5000] << endl;

			memcpy(UobsAll + trace_tmp * ip->Nt_obs, 
				ip->St[is].Obs,
				sizeof(float) * ip->Nt_obs * ip->St[is].rn);

			trace_tmp += ip->St[is].rn;
		}
		sprintf(TrueSg, "../data/TrueSG_passive_test.sgy");
		WriteData(TrueSg, (usht)ip->Nt_obs, (int)Rn_all, 
			(usht)(ip->dt_obs * 1000000), UobsAll, 1);

		// initial shot gather
		/*trace_tmp = 0;
		memset((void *)UobsAll, 0, sizeof(float) * Rn_all * ip->Nt_obs);
		for (int is = Vars->Startshot; is < Vars->Startshot + Vars->NshotNode; is++)
		{
			memcpy(UobsAll + trace_tmp * ip->Nt_obs, 
				ip->St[is].Cal,
				sizeof(float) * ip->Nt_obs * ip->St[is].rn);

			trace_tmp += ip->St[is].rn;
		}
		sprintf(CurrSg, "../../../Data/CurrSG_true_fre.sgy");
		WriteData(CurrSg, (usht)ip->Nt_obs, (int)Rn_all, 
			(usht)(ip->dt_obs * 1000000), UobsAll, 1);

		// residual shot gather
		trace_tmp = 0;
		memset((void *)UobsAll, 0, sizeof(float) * Rn_all * ip->Nt_obs);
		for (int is = Vars->Startshot; is < Vars->Startshot + Vars->NshotNode; is++)
		{
			memcpy(UobsAll + trace_tmp * ip->Nt_obs, 
				ip->St[is].Res,
				sizeof(float) * ip->Nt_obs * ip->St[is].rn);

			trace_tmp += ip->St[is].rn;
		}
		sprintf(ResSg, "../../../Data/ResSG_true_fre.sgy");
		WriteData(ResSg, (usht)ip->Nt_obs, (int)Rn_all, 
			(usht)(ip->dt_obs * 1000000), UobsAll, 1);*/
		

		/*WriteData(CurrSg, (usht)Pa->Nt, (int)ip->St[0].rn, 
			(usht)(Pa->dt * 1000000), sgs_c + (Gvs->NshotNode - 1) * Pa->Nt * ip->St[0].rn, 1);
		WriteData(ResEISg, (usht)Pa->Nt, (int)ip->St[0].rn,
			(usht)(Pa->dt * 1000000), sgs_r + (Gvs->NshotNode - 1) * Pa->Nt * ip->St[0].rn, 1);

		delete []UobsAll;*/

	}

	// Output results
	if(commRank == 0&&1) 
	{
		cout << "\tWriting the inverted velocity, gradient and objective function value to .sgy..." << endl;

		char GradVp[255];
		char Obj[255];

		sprintf(GradVp, "../data/Gradient_%.2f_%.2f_%d.sgy", 
			(ip->StartFreq / 2.0f / PI),
			((ip->StartFreq + (ip->FreqN - 1) * ip->StepFreq) / (2.0f * PI)),
			ip->FreqN);
		sprintf(Obj, "../data/ObjectiveValue.sgy");

		WriteData(InvVp, 
			Pa->Nz, 
			Pa->Nx, 
			Pa->dz * 1000, 
			ip->CurrVp, 
			0);

		WriteData(GradVp, 
			Pa->Nz, 
			Pa->Nx, 
			Pa->dz * 1000, 
			ip->GradVp, 
			0);

		/*WriteData(Obj, 
			ip->IterN, 
			1, 
			1000, 
			ip->ObjIter, 
			1);*/

		cout << "\tFinished Writing." << endl;
		cout << "\n" << "\tThe whole process has finished and PASSED\n" << endl;
	}

	return 0;
}

void my_abort(int err)
{
	cout << "Test FAILED\n";
	MPI_Abort(MPI_COMM_WORLD, err);
}