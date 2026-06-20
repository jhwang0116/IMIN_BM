#define HEAD_INFO

#include "sfmt/SFMT.h"
#include "head.h"

class Argument {
public:
    unsigned int k;
    string dataset;
    string res;
    string algo;
    int Rumor_num;
    double delta;
    double gamma;
    double beta;
    double mu;
    double epsilon;
    double eta;
    double tau;
    double theta_l;
    double eta_ratio;
};

#include "graph.h"
#include "infgraph.h"
#include "Sandwich.h"



void run_with_parameter(InfGraph& g,  Argument& arg)
{
    CP::CP_based(g, arg);

    //OutputSeedSetToFile(g.seedSet, arg);
}
void Run(int argn, char** argv)
{
    Argument arg;

    arg.k = 0;

    for (int i = 0; i < argn; i++)
    {
        if (argv[i] == string("-k"))
            arg.k = atoi(argv[i + 1]);
        if (argv[i] == string("-dataset"))
            arg.dataset = argv[i + 1];
        if (argv[i] == string("-algo"))
            arg.algo = argv[i + 1];
        if (argv[i] == string("-rumorNum"))
            arg.Rumor_num = atoi(argv[i + 1]);
        if (argv[i] == string("-delta"))
            arg.delta = stod(argv[i + 1]);
        if (argv[i] == string("-mu"))
            arg.mu = stod(argv[i + 1]);
        if (argv[i] == string("-gamma"))
            arg.gamma = stod(argv[i + 1]);
        if (argv[i] == string("-beta"))
            arg.beta = stod(argv[i + 1]);
        if (argv[i] == string("-epsilon"))
            arg.epsilon = stod(argv[i + 1]);
        if (argv[i] == string("-eta_ratio"))
            arg.eta_ratio = stod(argv[i + 1]);
        if (argv[i] == string("-eta"))
            arg.eta = stod(argv[i + 1]);
        if (argv[i] == string("-tau"))
            arg.tau = stod(argv[i + 1]);
        if (argv[i] == string("-thetal"))
            arg.theta_l = stod(argv[i + 1]);
    }
    ASSERT(arg.dataset != "");
    string temp_name = arg.dataset.substr(arg.dataset.find_last_of("/") + 1);
    arg.res = "results/res_" + temp_name + "_|S|=" + to_string(arg.Rumor_num) 
        + "_ETAratio=" + to_string(arg.eta_ratio) + "_algo=" + arg.algo;
    arg.dataset = arg.dataset + "/";
    string graph_file;
    graph_file = arg.dataset + "graph_ic.inf";
    InfGraph g(arg.dataset, graph_file);
    run_with_parameter(g, arg);
}


int main(int argn, char** argv)
{
    __head_version = "v1";
    OutputInfo info(argn, argv);

    Run(argn, argv);
}

