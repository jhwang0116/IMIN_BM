#pragma once
#pragma once
#include <chrono>
#include <ctime>
#include <ratio>
#include <queue>
#include <ctime>
//#include "infgraph.h"
#define e exp(1)
#define c 2*(exp(1)-2)

using namespace std::chrono;

class Math {
public:
	static double log2(int n) {
		return log(n) / log(2);
	}
	static double logcnk(int n, int k) {
		double ans = 0;
		for (int i = n - k + 1; i <= n; i++)
		{
			ans += log(i);
		}
		for (int i = 1; i <= k; i++)
		{
			ans -= log(i);
		}
		return ans;
	}
};

class CP
{
private:


public:
	

	static void CP_based(InfGraph& g, Argument& arg)
	{

		sfmt_t sfmtSeed;
		sfmt_init_gen_rand(&sfmtSeed, rand());


		string rumor_file;
		rumor_file = arg.dataset + "rumorSet_" + to_string(arg.Rumor_num) + ".txt";
		ifstream inFile(rumor_file);
		
		if (inFile.is_open())
		{
			int number;
			while (inFile >> number)
			{
				g.rumorSet.push_back(number);
				g.isRumor[number] = true;
			}
			g.isRumor[g.n] = true;
			inFile.close();
		}
		else
		{
			std::cerr << "Unable to open input file!" << std::endl;
		}
		vector<int>CB;//out_neighbor set
		vector<int>is_ON(g.n, 0);
		for (int node : g.rumorSet)
		{
			for (int i = 0; i < g.gT[node].size(); i++)
			{
				int v = g.gT[node][i];
				if (!is_ON[v])
				{
					CB.push_back(v);
					is_ON[v] = 1;
				}
			}
		}
		ofstream of(arg.res, ios::app);
		g.init_hyper_graph();
		double inf1 = g.MC_based_estimate(g.rumorSet, 50000);
		cout << "estimate influence by Mente-Carlo is: " << inf1 << endl;
		arg.eta= arg.eta_ratio* inf1;
		cout << "eta is set to: " << arg.eta << endl;

		g.get_reachable_node(g.Rnode);
		cout << "reachable node size: " << g.Rnode.size() << endl;
		high_resolution_clock::time_point startTime = high_resolution_clock::now();
		
		if(arg.algo == "APP+")
		{
			g.AP_BM_plus(g,arg);
		}
		else if(arg.algo == "APP")
		{
			g.AP_BM(g,arg);
		}
		else if(arg.algo == "Heur")
		{
			g.Heur_BM(g, arg);
		}
		else if(arg.algo == "Base")
		{
			g.Base_BM(g, arg);
		}

		high_resolution_clock::time_point endTime = high_resolution_clock::now();
		duration<double> interval = duration_cast<duration<double>>(endTime - startTime);
		cout << "time:" << interval.count() << endl;

		g.Delete_Node(g.B);
		double inf2 = g.MC_based_estimate(g.rumorSet, 50000);
		double decreased_influence = inf1 - inf2;

		double ratio = decreased_influence	/ arg.eta;
		
		cout <<"ratio: " << ratio << endl;
		cout<<"size of B: " << g.B.size() << endl;
		of << g.B.size() << "\t" << ratio << "\t" << (double)interval.count() <<  endl;

		of.close();
	}
};
