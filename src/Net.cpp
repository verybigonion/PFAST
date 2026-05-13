#include "Net.h"

// TV loss
torch::Tensor tv_loss_vel(torch::Tensor vel)
{
    auto dz = vel.slice(0,1) - vel.slice(0,0,-1);
    auto dx = vel.slice(1,1) - vel.slice(1,0,-1);

    return torch::sum(torch::abs(dz)) +
           torch::sum(torch::abs(dx));
}


// gradient: CPU to Tensor
torch::Tensor grad_to_tensor(Model *model)
{
	torch::Tensor grad_tensor =
        torch::from_blob(model->grad,
                         {model->Nz, model->Nx},
                         torch::TensorOptions().dtype(torch::kDouble));

    return grad_tensor.clone();
}

// optimizer: Adam
void optimize_adam(Model *model, torch::optim::Optimizer *opt)
{
    torch::Tensor grad_tensor = grad_to_tensor(model);

    opt->zero_grad();

    model->vel_tensor.mutable_grad() = grad_tensor;

    opt->step();
}

// optimizer: LBFGS
void optimize_lbfgs(Model *model, torch::optim::LBFGS *opt)
{
    torch::Tensor grad_tensor = grad_to_tensor(model);

    opt->zero_grad();

    model->vel_tensor.mutable_grad() = grad_tensor;

    auto closure = [&]()
    {
        return model->vel_tensor.sum();  
    };

    opt->step(closure);
}

// velocity: Tensor to CPU
void tensor_to_double(Model *model)
{
    torch::Tensor v = model->vel_tensor.cpu().contiguous();

    double *ptr = v.data_ptr<double>();

    int n = model->Nx * model->Nz;

    for(int i=0;i<n;i++)
        model->vel[i] = ptr[i];
}

