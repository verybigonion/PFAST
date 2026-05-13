#pragma once
#include <torch/torch.h>
#include <vector>
#include <cmath>
#include <tuple>
#include <string>


// velocity interface of C and LibTorch
typedef struct{

    int Nz;
    int Nx;

    double *vel;     // velocity model
    double *grad;    // velocity gradient

    torch::Tensor vel_tensor;   // velocity tensor

} Model;


// ==== INR Network
struct IRNImpl : torch::nn::Module
{
public:
    std::vector<int> neuron;
    torch::nn::ModuleList linear;
    torch::nn::ModuleList dropout;

    double omega_0;
    bool d_flag;
    bool outermost_linear;
    std::string activation_name;

    // 构造函数
    IRNImpl(
        const std::vector<int>& neuron_,
        double omega_0_,
        double prob,
        bool bias,
        bool dropout_flag,
        bool outermost_linear_,
        const std::string& activation)
        : neuron(neuron_), omega_0(omega_0_), d_flag(dropout_flag),
          outermost_linear(outermost_linear_), activation_name(activation)
    {
        // 初始化线性层
        for (size_t i = 0; i < neuron.size() - 1; ++i)
        {
            auto layer = torch::nn::Linear(torch::nn::LinearOptions(neuron[i], neuron[i+1]).bias(bias));
            linear->push_back(layer);
            register_module("linear" + std::to_string(i), layer);

            if (d_flag)
            {
                auto drop = torch::nn::Dropout(prob);
                dropout->push_back(drop);
                register_module("dropout" + std::to_string(i), drop);
            }
        }

        init_weights();
    }

    // 激活函数
    torch::Tensor activation(torch::Tensor x)
    {
        if (activation_name == "relu")
            return torch::relu(x);
        else
            return torch::sin(x);
    }

    // SIREN初始化
    void init_weights()
    {
        torch::NoGradGuard no_grad;

        auto lin0 = linear[0]->as<torch::nn::Linear>();
        lin0->weight.uniform_(-1.0 / neuron[0], 1.0 / neuron[0]);

        for (size_t i = 1; i < linear->size(); ++i)
        {
            auto lin = linear[i]->as<torch::nn::Linear>();
            double bound = std::sqrt(6.0 / neuron[i]) / omega_0;
            lin->weight.uniform_(-bound, bound);
        }
    }

    // forward
    std::tuple<torch::Tensor, torch::Tensor> forward(torch::Tensor coords)
    {
        coords = coords.clone().detach();
        coords.set_requires_grad(true);

        auto lin0 = linear[0]->as<torch::nn::Linear>();
        torch::Tensor feature = activation(omega_0 * lin0->forward(coords));

        for (size_t i = 1; i < linear->size(); ++i)
        {
            if (d_flag)
            {
                auto drop = dropout[i-1]->as<torch::nn::Dropout>();
                feature = drop->forward(feature);
            }

            auto lin = linear[i]->as<torch::nn::Linear>();
            feature = lin->forward(feature);

            if (!outermost_linear || i + 1 < linear->size())
                feature = activation(omega_0 * feature);
        }

        return {feature, coords};
    }
};

// ModuleHolder
TORCH_MODULE(IRN);

//////////////////////////////////////////////////////////////
// INR Velocity Model
//////////////////////////////////////////////////////////////
struct INRVelocityModel
{
    int nx;
    int nz;
    double dz;

    torch::Tensor coords;

    IRN& vel_net;           // 使用引用，不拷贝 ModuleHolder
    torch::Device device;

    // 构造函数
    INRVelocityModel(int nx_, int nz_, double dz_, IRN& net, const torch::Device& device_)
        : nx(nx_), nz(nz_), dz(dz_), vel_net(net), device(device_)
    {
        build_coords();
    }

    // 构建坐标张量
    void build_coords()
    {
        auto dtype = torch::TensorOptions().dtype(torch::kFloat32).device(device);

        auto x = torch::linspace(-1.0, 1.0, nx, dtype);
        auto z = torch::linspace(-1.0, 1.0, nz, dtype);

        auto grids = torch::meshgrid({z, x},"ij"); // 返回 {Z,X}
        auto Z = grids[0];
        auto X = grids[1];

        coords = torch::stack({X, Z}, -1).view({-1, 2}); // [nz*nx, 2]
    }

    // forward 返回速度模型 [nz, nx]
    torch::Tensor forward()
    {
        auto result = vel_net->forward(coords);  // forward 可直接调用
        auto vel = std::get<0>(result);
        vel = vel.view({nz, nx});
        return vel;
    }

    // 返回原始 float* 指针，可直接给 CUDA solver
    float* data_ptr()
    {
        return forward().data_ptr<float>();
    }
};


//////////////////////////////////////////////////////////////
// ExplicitFreqLayer
//////////////////////////////////////////////////////////////

struct ExplicitFreqLayerImpl : torch::nn::Module
{
public:
    int in_features;
    int out_features;

    int freq_num;
    int phi_num;

    double freq_start;
    double freq_step;

    double alpha;
    double omega_0;

    bool is_first;
    bool is_last;

    torch::Tensor bases;
    torch::Tensor lamb;
    torch::Tensor bias;

    ExplicitFreqLayerImpl(
        int in_f,
        int out_f,
        double freq_start_,
        double freq_step_,
        int freq_num_,
        int phi_num_,
        double alpha_,
        double omega0,
        bool first,
        bool last)
        : in_features(in_f),
          out_features(out_f),
          freq_start(freq_start_),
          freq_step(freq_step_),
          freq_num(freq_num_),
          phi_num(phi_num_),
          alpha(alpha_),
          omega_0(omega0),
          is_first(first),
          is_last(last)
    {
        bases = register_parameter("bases", init_bases(), false);

        lamb = register_parameter(
            "lamb",
            torch::empty({out_features, freq_num * phi_num}));

        bias = register_parameter(
            "bias",
            torch::zeros(out_features));

        init_lamb();
    }

    torch::Tensor init_bases()
    {
        auto phi_set = torch::linspace(0, 2*M_PI*(phi_num-1)/phi_num, phi_num);

        auto freq_index = torch::arange(freq_num);
        auto freq = freq_start + freq_index * freq_step;

        torch::Tensor points;

        if (is_first)
        {
            double T_max = 2 * M_PI / freq_step;
            points = torch::linspace(-T_max/2, T_max/2, in_features);
        }
        else
        {
            points = torch::linspace(-M_PI, M_PI, in_features);
        }

        int total_bases = freq_num * phi_num;

        auto bases_tensor = torch::zeros({total_bases, in_features});

        int idx = 0;

        for (int i = 0; i < freq_num; i++)
        {
            double f = freq[i].item<double>();

            for (int j = 0; j < phi_num; j++)
            {
                double phi = phi_set[j].item<double>();

                bases_tensor[idx] = torch::cos(f * points + phi);
                idx++;
            }
        }

        bases_tensor = alpha * bases_tensor;

        return bases_tensor;
    }

    void init_lamb()
    {
        torch::NoGradGuard no_grad;

        int m = lamb.size(1);

        for (int i = 0; i < m; i++)
        {
            auto base_norm = torch::norm(bases[i], 2).item<double>();

            double bound = std::sqrt(6.0 / m) / (base_norm * omega_0);

            lamb.index({torch::indexing::Slice(), i}).uniform_(-bound, bound);
        }
    }

    torch::Tensor forward(torch::Tensor x)
    {
        auto original_shape = x.sizes();

        auto x_flat = x.view({-1, original_shape.back()});

        auto weight = torch::mm(lamb, bases);

        auto output_flat =
            torch::mm(x_flat, weight.t()) +
            bias.unsqueeze(0);

        std::vector<int64_t> new_shape(
            original_shape.begin(),
            original_shape.end() - 1);

        new_shape.push_back(out_features);

        auto output = output_flat.view(new_shape);

        return output;
    }
};

TORCH_MODULE(ExplicitFreqLayer);



//////////////////////////////////////////////////////////////
// IRN_fr
//////////////////////////////////////////////////////////////
struct IRN_frImpl : torch::nn::Module
{
public:
    std::vector<int> neuron;

    torch::nn::ModuleList layers;
    torch::nn::ModuleList dropout;

    double omega_0;

    double freq_start;
    double freq_step;

    int freq_num;
    int phi_num;

    double alpha;

    bool d_flag;
    bool outermost_linear;

    std::string activation_name;

    IRN_frImpl(
        const std::vector<int>& neuron_,
        double omega_0_,
        double freq_start_,
        double freq_step_,
        int freq_num_,
        int phi_num_,
        double alpha_,
        double prob,
        bool dropout_flag,
        bool outermost_linear_,
        const std::string& activation)
        : neuron(neuron_),
          omega_0(omega_0_),
          freq_start(freq_start_),
          freq_step(freq_step_),
          freq_num(freq_num_),
          phi_num(phi_num_),
          alpha(alpha_),
          d_flag(dropout_flag),
          outermost_linear(outermost_linear_),
          activation_name(activation)
    {
        for (size_t i = 0; i < neuron.size() - 1; ++i)
        {
            int in_dim = neuron[i];
            int out_dim = neuron[i+1];

            bool is_first = (i == 0);
            bool is_last  = (i == neuron.size() - 2);

            if (is_last && outermost_linear)
            {
                auto layer = torch::nn::Linear(in_dim, out_dim);

                layers->push_back(layer);
                register_module("linear" + std::to_string(i), layer);
            }
            else
            {
                auto layer = ExplicitFreqLayer(
                    in_dim,
                    out_dim,
                    freq_start,
                    freq_step,
                    freq_num,
                    phi_num,
                    alpha,
                    omega_0,
                    is_first,
                    is_last);

                layers->push_back(layer);
                register_module("freq" + std::to_string(i), layer);
            }

            if (d_flag && !(is_last && outermost_linear))
            {
                auto drop = torch::nn::Dropout(prob);

                dropout->push_back(drop);
                register_module("dropout" + std::to_string(i), drop);
            }
        }
    }

    torch::Tensor activation(torch::Tensor x)
    {
        if (activation_name == "relu")
            return torch::relu(x);
        else
            return torch::sin(x);
    }

    std::tuple<torch::Tensor, torch::Tensor> forward(torch::Tensor coords)
    {
        coords = coords.clone().detach();
        coords.set_requires_grad(true);

        torch::Tensor x = coords;

        for (size_t i = 0; i < layers->size(); ++i)
        {
            if (auto layer = layers[i]->as<ExplicitFreqLayer>())
            {
                x = layer->forward(x);
            }
            else if (auto layer = layers[i]->as<torch::nn::Linear>())
            {
                x = layer->forward(x);
            }

            if (!(outermost_linear && i == layers->size()-1))
                x = activation(omega_0 * x);

            if (d_flag && i < layers->size()-1)
            {
                auto drop = dropout[i]->as<torch::nn::Dropout>();
                x = drop->forward(x);
            }
        }

        return {x, coords};
    }
};

TORCH_MODULE(IRN_fr);


struct INR_frVelocityModel
{
    int nx;
    int nz;
    double dz;

    torch::Tensor coords;

    IRN_fr& vel_net;        // 使用引用
    torch::Device device;

    // 构造函数
    INR_frVelocityModel(int nx_, int nz_, double dz_, IRN_fr& net, const torch::Device& device_)
        : nx(nx_), nz(nz_), dz(dz_), vel_net(net), device(device_)
    {
        build_coords();
    }

    // 构建坐标张量
    void build_coords()
    {
        auto dtype = torch::TensorOptions()
                        .dtype(torch::kFloat32)
                        .device(device);

        auto x = torch::linspace(-1.0, 1.0, nx, dtype);
        auto z = torch::linspace(-1.0, 1.0, nz, dtype);

        // 使用 ij indexing
        auto grids = torch::meshgrid({z, x}, "ij");

        auto Z = grids[0];
        auto X = grids[1];

        // [nz,nx,2] → [nz*nx,2]
        coords = torch::stack({X, Z}, -1).view({-1, 2});
    }

    // forward 返回速度模型
    torch::Tensor forward()
    {
        auto result = vel_net->forward(coords);

        auto vel = std::get<0>(result);

        vel = vel.view({nz, nx});

        return vel;
    }

    // 返回原始指针（给CUDA solver）
    float* data_ptr()
    {
        return forward().data_ptr<float>();
    }
};


// TV loss
torch::Tensor tv_loss_vel(torch::Tensor vel);


// gradient: CPU to Tensor
torch::Tensor grad_to_tensor(Model *model);

// optimizer: Adam
void optimize_adam(Model *model, torch::optim::Optimizer *opt);

// optimizer: LBFGS
void optimize_lbfgs(Model *model, torch::optim::LBFGS *opt);

// velocity: Tensor to CPU
void tensor_to_double(Model *model);