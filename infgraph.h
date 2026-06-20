#include "iheap.h"
#include <queue>	//priority_queue
#include <utility>  // pair
#include <numeric>
#include <algorithm>
#include <cmath>	// for ceil function
#include <limits>   // for std::numeric_limits
class InfGraph: public Graph
{
private:
	//vector<bool> activated;
    vector<bool> visit;
    vector<int> visit_mark;
	
public:
    vector<vector<int>> hyperG;
    vector<vector<int>> hyperGT;
	vector<vector<int>> SampleG;
	vector<vector<int>> SampleGT;
	vector<vector<int>> hyperG_2;
	vector<vector<int>> hyperGT_2;
	vector<vector<int>> SampleG_2;
	vector<vector<int>> SampleGT_2;
	vector<int>Rnode;
	vector<vector<int>> LhyperG;//LRR1
	vector<vector<int>> LhyperGT;
	vector<vector<int>> LhyperG_2;//LRR2
	vector<vector<int>> LhyperGT_2;//LRR2
	vector<double>influenced;//for estimate opt
	vector<double>influenced_deg;//for heuristic
	vector<int> ActNode;
	int tmp_count;
	int S;
	double sumc;
	vector<int> Dfn; 
	vector<int> Ord; 
	vector<int> Parent; 
	vector<double>C;
	
	int Stamp;
	vector<int> uni; 
	vector<int> mn;  
	vector<int> Sdom; 
	vector<int> Idom; 
	vector<vector<int>> SdomTree;

	sfmt_t sfmtSeed;
	vector<int> UB_seedSet;
	vector<int> LB_seedSet;
	vector<int> Or_seedSet;
	vector<int> seedSet;
	vector<int> rumorSet;
	vector<int> ReachableNode;
	vector<bool> isReach;
	vector<bool> isRumor;
	vector<bool> isSelect;
	vector<int> Dec;
	vector<int> B, B_U, B_L;
    vector<vector<int>> L1, L2;
    vector<vector<int>> L1_reverse_index;
	vector<vector<int>> R1;
	vector<vector<int>> R2;
	vector<vector<int>> CP_sequence_indices;
	vector<vector<vector<int>>> DFS_trees; // 存储生成的DFS trees集合

    InfGraph(string folder, string graph_file): Graph(folder, graph_file)
    {
        srand(time(NULL));
        sfmt_init_gen_rand(&sfmtSeed , rand());		
        visit = vector<bool> (n+1);
        visit_mark = vector<int> (n+1);
		Dec = vector<int>(n+1);
		isRumor = vector<bool>(n+1);
		C = vector<double>(n + 1, 0);
		influenced = vector<double>(n + 1, 0);
		influenced_deg = vector<double>(n + 1, 0);
		isSelect = vector<bool>(n+1);
		isReach = vector<bool>(n + 1);
		//activated = vector<bool>(n, false);
		hyperG.resize(n+1, vector<int>());
		LhyperG.resize(n + 1, vector<int>());
		hyperG_2.resize(n + 1, vector<int>());
		LhyperG_2.resize(n + 1, vector<int>());
		SampleG.resize(n+1, vector<int>());
		SampleG_2.resize(n + 1, vector<int>());
		DFS_trees.clear();
    }

    void init_hyper_graph(){
		for (auto& hyper : hyperG)hyper.clear();
		for (auto& hyperT : hyperGT)vector<int>().swap(hyperT);
		hyperGT.clear();
		for (auto& hyper : LhyperG)hyper.clear();
		for (auto& hyperT : LhyperGT)vector<int>().swap(hyperT);
		LhyperGT.clear();
		for (auto& hyper : SampleG)hyper.clear();
		for (auto& hyperT : SampleGT)vector<int>().swap(hyperT);
		SampleGT.clear();

		for (auto& hyper : hyperG_2)hyper.clear();
		for (auto& hyperT : hyperGT_2)vector<int>().swap(hyperT);
		hyperGT_2.clear();
		for (auto& hyper : LhyperG_2)hyper.clear();
		for (auto& hyperT : LhyperGT_2)vector<int>().swap(hyperT);
		LhyperGT_2.clear();
		for (auto& hyper : SampleG_2)hyper.clear();
		for (auto& hyperT : SampleGT_2)vector<int>().swap(hyperT);
		SampleGT_2.clear();
		//seedSet.clear();
		for (int i = 0; i < n; i++)
			isSelect[i] = false;
		CP_sequence_indices.clear();
		DFS_trees.clear();
    }

	char* map_file(const char* fname, size_t& length)
	{
		int fd = open(fname, O_RDONLY);
		if (fd == -1)
			handle_error("open");

		// obtain file size
		struct stat sb;
		if (fstat(fd, &sb) == -1)
			handle_error("fstat");

		length = sb.st_size;

		char* addr = static_cast<char*>(mmap(NULL, length, PROT_READ, MAP_PRIVATE, fd, 0u));
		if (addr == MAP_FAILED)
			handle_error("mmap");

		// TODO close fd at some point in time, call munmap(...)
		close(fd);
		return addr;
	}
	double MC_based_estimate(vector<int> rumorNode, int count)
	{
		vector<int> vis;
		vis.resize(n);
		double sum = 0;
		for (int tag = 1; tag <= count; tag++)
		{
			//vector<vector<int>> eSample;
			//eSample.resize(n);
			queue<int> q;
			for (int x : rumorNode)
				q.push(x), vis[x] = -tag, sum += 1.0;
			while (!q.empty())
			{
				int x = q.front();
				q.pop();
				for (int i = 0; i < gT[x].size(); i++)
				{
					if (probT[x][i] == 0)
						continue;
					if (probT[x][i] >= sfmt_genrand_real1(&sfmtSeed))
					{
						//eSample[x].push_back(gT[x][i]);
						if (vis[gT[x][i]] != -tag)
							q.push(gT[x][i]), vis[gT[x][i]] = -tag, sum += 1.0, C[gT[x][i]]++;
					}
				}
			}
		}
		return sum / ((double)count);
	}

	

	void gen_sample_2(vector<vector<int>>& sample, vector<int>rumorset, vector<int>& ReachableNode, vector<int>& vis, int tag) {

		queue<int> q;

		for (auto x : rumorset)
			q.push(x), vis[x] = -1;
		while (!q.empty())
		{
			int x = q.front();
			q.pop();
			for (int i = 0; i < gT[x].size(); i++)
			{
				if (probT[x][i] == 0)
					continue;
				if (probT[x][i] >= sfmt_genrand_real1(&sfmtSeed))
				{
					sample[x].push_back(gT[x][i]);
					if (vis[gT[x][i]] != -1)
						q.push(gT[x][i]), vis[gT[x][i]] = -1, ReachableNode.push_back(gT[x][i]);
				}
			}
		}
	}

	

	struct tl
	{
		int clk;
		vector<int> fa, idx, ridx, c, best, semi, idom, sum;
		vector<vector<int>> dt, G, rG;
		void init(int n, vector<vector<int>> e)
		{
			G.clear();
			G = e;
			fa.clear();
			fa.resize(n + 1);
			idx.clear();
			idx.resize(n + 1);
			ridx.clear();
			ridx.resize(n + 1);
			c.clear();
			c.resize(n + 1);
			best.clear();
			best.resize(n + 1);
			dt.clear();
			dt.resize(n + 1);
			rG.clear();
			rG.resize(n + 1);
			semi.clear();
			semi.resize(n + 1);
			idom.clear();
			idom.resize(n + 1);
			sum.clear();
			sum.resize(n + 1);
			clk = 0;
			for (int i = 0; i <= n; i++)
			{
				sum[i] = 0;
				c[i] = -1;
				semi[i] = i;
				best[i] = i;
				idx[i] = 0;
				for (int v : G[i])
					rG[v].push_back(i);
			}
		}
		void dfs(int u)
		{
			idx[u] = ++clk;
			ridx[clk] = u;
			for (int& v : G[u])
				if (!idx[v])
				{
					fa[v] = u;
					dfs(v);
				}
		}
		int fix(int x)
		{
			if (c[x] == -1)
				return x;
			int& f = c[x], rt = fix(f);
			if (idx[semi[best[x]]] > idx[semi[best[f]]])
				best[x] = best[f];
			return f = rt;
		}

		void compute(int x)
		{
			sum[x] = 1;
			for (auto y : dt[x])
			{
				compute(y);
				sum[x] += sum[y];
			}
		}
		void go(int rt)
		{
			dfs(rt);
			for (int i = clk; i > 1; i--)
			{
				int x = ridx[i], mn = clk + 1;
				for (int& u : rG[x])
				{
					if (!idx[u])
						continue;
					fix(u);
					mn = min(mn, idx[semi[best[u]]]);
				}
				c[x] = fa[x];
				dt[semi[x] = ridx[mn]].push_back(x);
				x = ridx[i - 1];
				for (int& u : dt[x])
				{
					fix(u);
					if (semi[best[u]] != x)
						idom[u] = best[u];
					else
						idom[u] = x;
				}
				dt[x].clear();
			}
			for (int i = 2; i <= clk; i++)
			{
				int u = ridx[i];
				if (idom[u] != semi[u])
					idom[u] = idom[idom[u]];
				dt[idom[u]].push_back(u);
				// cout<<idom[u]<<" "<<u<<endl;
			}
			//compute(rt);
		}
		void construct_CPset(int rt, vector<vector<int>>& hyperG, vector<vector<int>>& hyperGT, vector<bool>isRumor, int& j)
		{
			vector<int>tg;
			tg.resize(rt);//tg[u]=j,u denotes node, j denotes the tag of CPset
			for (int i = 2; i <= clk; i++)
			{
				int v = ridx[i];
				if (isRumor[v] == 0)
				{
					if (isRumor[idom[v]] == 1)
					{
						hyperG[v].push_back(j);
						hyperGT[j].push_back(v);
						tg[v] = j;
						j++;
					}
					else if (isRumor[idom[v]] == 0)
					{
						hyperG[v].push_back(j);
						hyperGT[j].push_back(v);
						int tag = tg[idom[v]];
						for (int node : hyperGT[tag])
						{
							hyperG[node].push_back(j);
							hyperGT[j].push_back(node);
						}
						tg[v] = j;
						j++;
					}
				}

			}
		}

		int construct_CPset_with_bl(int rt, vector<int>isBL, vector<vector<int>>& hyperG, vector<vector<int>>& hyperGT, vector<bool>isRumor, int& j)
		{
			vector<int>tg;
			tg.resize(rt);//tg[u]=j,u denotes node, j denotes the tag of CPset
			int cnt=0;
			for (int i = 2; i <= clk; i++)
			{
				int v = ridx[i];
				if (isRumor[v] == 0)
				{
					if (isRumor[idom[v]] == 1)
					{
						hyperG[v].push_back(j);
						hyperGT[j].push_back(v);
						tg[v] = j;
						j++;
						if(isBL[v] == 1) cnt++;
					}
					else if (isRumor[idom[v]] == 0)
					{
						int flag=0;
						hyperG[v].push_back(j);
						hyperGT[j].push_back(v);
						if(isBL[v] == 1) flag=1;

						int tag = tg[idom[v]];
						for (int node : hyperGT[tag])
						{
							hyperG[node].push_back(j);
							hyperGT[j].push_back(node);
							if(isBL[node] == 1) flag=1;
						}
						if(flag == 1) cnt++;
						tg[v] = j;
						j++;
					}
				}

			}
			return cnt;
		}

		int construct_CPset_early_stop(int rt, vector<int> isBL, vector<bool>isRumor)
		{
			int j=0;
			vector<int>tg;
			tg.resize(rt);//tg[u]=j,u denotes node, j denotes the tag of CPset
			vector<int>covered;
			covered.resize(rt, 0);
			int cnt=0;
			for (int i = 2; i <= clk; i++)
			{
				int v = ridx[i];
				if (isRumor[v] == 0)
				{
					if (isRumor[idom[v]] == 1)
					{
						tg[v] = j;
						if(isBL[v] == 1)
						{
							cnt++;
							covered[j]=1;
						} 
						j++;
					}
					else if (isRumor[idom[v]] == 0)
					{
						tg[v] = j;
						if(isBL[v] == 1) covered[j]=1;
						int tag = tg[idom[v]];
						if(covered[tag] == 1) covered[j]=1;
						if(covered[j]==1) cnt++;
						j++;
					}
				}

			}
			return cnt;
		}


		void construct_LRRset_v2(int n, int node, vector<vector<int>>& LhyperG, vector<vector<int>>& LhyperGT, int tag, vector<bool>isRumor, vector<vector<int>> sample_reverse)
		{
			auto uStart = node;
			unsigned int n_visit_mark = 0, curIdx = 0;
			vector<int>tmp_visit_mark;
			tmp_visit_mark.resize(n, 0);
			vector<bool>tmp_visit;
			tmp_visit.resize(n, 0);
			tmp_visit_mark[n_visit_mark++] = uStart;
			tmp_visit[uStart] = true;
			LhyperG[uStart].push_back(tag);
			while (curIdx < n_visit_mark) {
				int i = tmp_visit_mark[curIdx++];
				for (int j = 0; j < (int)sample_reverse[i].size(); j++) {
					int v = sample_reverse[i][j];
					if (tmp_visit[v] || isRumor[v] )continue;
					tmp_visit[v] = true;
					tmp_visit_mark[n_visit_mark++] = v;
					LhyperG[v].push_back(tag);
				}
			}
			LhyperGT.push_back(vector<int>(tmp_visit_mark.begin(), tmp_visit_mark.begin() + n_visit_mark));
		}
	} tree;

	

	static bool cmp(const pair<int, double>& a, const pair<int, double>& b) {
		return a.second > b.second;
	}

	void get_reachable_node(vector<int>& ReachableNode)
	{
		vector<int> vis;
		vis.resize(n ,0);
		
		
		queue<int> q;
		for (int x : rumorSet)
			q.push(x), vis[x] = 1;
		while (!q.empty())
		{
			int x = q.front();
			q.pop();
			for (int i = 0; i < gT[x].size(); i++)
			{
				if (vis[gT[x][i]] != 1)
					q.push(gT[x][i]), vis[gT[x][i]] = 1, ReachableNode.push_back(gT[x][i]);
				
			}
		}

	}
	static inline double logcnk(const size_t n, size_t k)
	{
		k = k < n - k ? k : n - k;
		double res = 0;
		for (auto i = 1; i <= k; i++) res += log(double(n - k + i) / i);
		return res;
	}
	static inline double pow2(const double t)
	{
		return t * t;
	}
	double self_inf_cal_CP(vector<int>seedset, int RRnum)
	{
		std::vector<bool> vecBoolVst = std::vector<bool>(RRnum);
		std::vector<bool> vecBoolSeed(n);
		for (auto seed : seedset) vecBoolSeed[seed] = true;
		for (auto seed : seedset)
		{
			for (auto node : hyperG_2[seed])
			{
				vecBoolVst[node] = true;
			}
		}
		return 1.0 * std::count(vecBoolVst.begin(), vecBoolVst.end(), true);
	}

	double self_inf_cal_LRR(vector<int>seedset, int RRnum)
	{
		std::vector<bool> vecBoolVst = std::vector<bool>(RRnum);
		std::vector<bool> vecBoolSeed(n);
		for (auto seed : seedset) vecBoolSeed[seed] = true;
		for (auto seed : seedset)
		{
			for (auto node : LhyperG_2[seed])
			{
				vecBoolVst[node] = true;
			}
		}
		return 1.0 * std::count(vecBoolVst.begin(), vecBoolVst.end(), true);
	}
	
	


	struct Node {
		int a;
		double b;

		Node(int a, double b) : a(a), b(b) {}
	};
	struct Compare {
		bool operator()(const Node& n1, const Node& n2) {
			return n1.b > n2.b;
		}
	};
	struct Compare1 {
		bool operator()(const Node& n1, const Node& n2) {
			return n1.b < n2.b;
		}
	};
		

	// functions for the BM problem
	double calculate_theta_max(const Argument& arg)
	{
		double eta = arg.eta;
		int V_s_size = Rnode.size();  // |V_s'|
		int S_size = rumorSet.size(); // |S|
		double mu_tilde = 1.0 / (3.0 * V_s_size - S_size + eta);
		double delta = arg.delta;
		
	
  		int eta_ceil = static_cast<int>(ceil(eta));
  		double e = exp(1.0);
  		double log_term = log(9.0 * (eta_ceil - 1) / delta) + (eta_ceil - 1) * log(e * n / (eta_ceil - 1));
  		
 		double numerator = ((2.0/3.0) * mu_tilde + 2.0) * V_s_size * log_term;
  		double denominator = eta * mu_tilde * mu_tilde;
  		return numerator / denominator;
	}

	void LRR_Gen(int target_list_id) { // 1 for L1, 2 for L2
		vector<vector<int>> sample(n);
		vector<int> vis(n, 0);
		vector<int> reachable; 
		gen_sample_2(sample, rumorSet, reachable, vis, 0);
		vector<int> lrr_set;
  		int ran = sfmt_genrand_uint32(&sfmtSeed) % Rnode.size();
		int	Idx = Rnode[ran];
  
		if(vis[Idx] == -1) {
  			vector<vector<int>> sample_reverse(n);
  			for (int i = 0; i < n; i++) {
				for (int v : sample[i])
					sample_reverse[v].push_back(i);
			}
  
			
  			vector<bool> tmp_visit(n, false);
  			queue<int> q;
			
			q.push(Idx);
			tmp_visit[Idx] = true;
			lrr_set.push_back(Idx);

			while (!q.empty()) {
				int u = q.front();
				q.pop();
				for (int v : sample_reverse[u]) {
					if (!tmp_visit[v] && !isRumor[v]) {
						tmp_visit[v] = true;
						q.push(v);
						lrr_set.push_back(v);
					}
				}
			}
		}
	
		if (target_list_id == 1) {
			// Add to L1 and update reverse index
			int lrr_id = L1.size(); 
			L1.push_back(lrr_set);
			for (int node : lrr_set) {
				L1_reverse_index[node].push_back(lrr_id);
			}
		} else if (target_list_id == 2) {
			L2.push_back(lrr_set);
		}
	}

	double coverage_set(const vector<int>& node_set, const vector<vector<int>>& lrr_sets) {
		int covered_sets = 0;
		for (const auto& lrr_set : lrr_sets) {
			bool is_covered = false;
			for (int u : node_set) {
				for (int v : lrr_set) {
					if (u == v) {
						is_covered = true;
						break;
					}
				}
				if (is_covered) break;
			}
			if (is_covered) {
				covered_sets++;
			}
		}
		return covered_sets;
	}
	
	int count_covered_sets(const vector<bool>& is_node_set, const vector<vector<int>>& lrr_sets) {
		if (lrr_sets.empty()) {
			return 0;
		}
		
		int covered_sets = 0;
		for (const auto& lrr_set : lrr_sets) {
			for (int node : lrr_set) {
				if (is_node_set[node]) {
					covered_sets++;
					break;
				}
			}
		}
		return covered_sets;
	}
	
	bool is_lrr_covered_by_rumor(const vector<int>& lrr) {
        for (int lrr_node : lrr) {
            if (isRumor[lrr_node]) {
                return true;
            }
        }
        return false;
    }

	bool is_lrr_covered_by_blocker(const vector<bool>& is_blocker_set, const vector<int>& lrr) {
        for (int lrr_node : lrr) {
            if (is_blocker_set[lrr_node]) {
                return true;
            }
        }
        return false;
    }


	double Psi(double eta, double mu, double delta) {
		// Definition from user: Ψ(η,μ,δ) = (2|V_s'|ln(1/δ)) / (ημ²)
		const int V_s_size = Rnode.size(); // |V_s'|
		const double numerator = 2.0 * V_s_size * log(1.0 / delta);
		const double denominator = eta * mu * mu;
		return numerator / denominator;
	}

	std::pair<std::vector<int>, std::vector<int>> thre_greedy_L1(const Argument& arg, double mu_dynamic)
	{
		vector<int> Bp, Bq;
		vector<int> coverage(n, 0); 
		size_t maxDeg = 0; 
		for (auto i = n; i--;) { 
			const auto deg = L1_reverse_index[i].size();
			coverage[i] = deg; 
			if (deg > maxDeg) maxDeg = deg; 
		}
		vector<vector<int>> degMap(maxDeg + 1); 
		for (auto i = n; i--;) { 
			//if (coverage[i] == 0) continue;
			degMap[coverage[i]].push_back(i); 
		}
		vector<int> sortedNode(n); 
		vector<int> nodePosition(n); 
		vector<int> degreePosition(maxDeg + 2); 
		uint32_t idxSort = 0;
		size_t idxDegree = 0;
		for (auto& nodes : degMap) { 
			degreePosition[idxDegree + 1] = degreePosition[idxDegree] + (uint32_t)nodes.size();
			idxDegree++;
			for (auto& node : nodes) {
				nodePosition[node] = idxSort;
				sortedNode[idxSort++] = node;
			}
		}
		std::vector<bool> edgeMark(L1.size(), false);
		double total_cov=0;
		
		while((double)Rnode.size() * total_cov/(double)L1.size()<(1-mu_dynamic)*arg.eta )
		{
			const auto seed = sortedNode.back(); 
			sortedNode.pop_back(); 
			Bq.push_back(seed);
			Bp.push_back(seed);
			total_cov += coverage[seed];
			
			
			coverage[seed] = 0; 
			for (auto edgeIdx : L1_reverse_index[seed]) { 
				if (L1[edgeIdx].size() == 0 || edgeMark[edgeIdx]) continue; 
				edgeMark[edgeIdx] = true; 
				for (auto nodeIdx : L1[edgeIdx]) { 
					if (coverage[nodeIdx] == 0) continue; 
					const auto currPos = nodePosition[nodeIdx]; 
					const auto currDeg = coverage[nodeIdx]; 
					const auto startPos = degreePosition[currDeg]; 
					const auto startNode = sortedNode[startPos]; 
					// Swap this node to the start position with the same degree, and update their positions in nodePosition
					std::swap(sortedNode[currPos], sortedNode[startPos]); 
					nodePosition[nodeIdx] = startPos; 
					nodePosition[startNode] = currPos;
					// Increase the start position of this degree by 1, and decrease the degree of this node by 1
					degreePosition[currDeg]++; 
					coverage[nodeIdx]--;
					
				}
			}
		}

		while((double)Rnode.size() * total_cov/(double)L1.size()<(1+mu_dynamic)*arg.eta )
		{
			const auto seed = sortedNode.back(); 
			sortedNode.pop_back(); 
			Bq.push_back(seed);
			total_cov += coverage[seed];
			
			
			coverage[seed] = 0; 
			for (auto edgeIdx : L1_reverse_index[seed]) { 
				if (L1[edgeIdx].size() == 0 || edgeMark[edgeIdx]) continue; 
				edgeMark[edgeIdx] = true; 
				for (auto nodeIdx : L1[edgeIdx]) { 
					if (coverage[nodeIdx] == 0) continue; 
					const auto currPos = nodePosition[nodeIdx]; 
					const auto currDeg = coverage[nodeIdx]; 
					const auto startPos = degreePosition[currDeg]; 
					const auto startNode = sortedNode[startPos]; 
					// Swap this node to the start position with the same degree, and update their positions in nodePosition
					std::swap(sortedNode[currPos], sortedNode[startPos]); 
					nodePosition[nodeIdx] = startPos; 
					nodePosition[startNode] = currPos;
					// Increase the start position of this degree by 1, and decrease the degree of this node by 1
					degreePosition[currDeg]++; 
					coverage[nodeIdx]--;
					
				}
			}
		}
		return {Bp, Bq};
	}

	double T_threshold(int a, int b, double gamma, double delta) {
		double term1 = 2.0 / (gamma * gamma);
		double term2 = b - a;
		double term3 = 1.0 + gamma;
		double term4 = (double)(b - a) / b + gamma / 3.0;
		double term5 = log(2.0 / delta);

		return term1 * term2 * term3 * term4 * term5;
	}

	void generate_some_CPseq(int count, const std::vector<int>& B = std::vector<int>())
	{
		// 备份原始概率
		std::vector<std::vector<double>> original_probT;
		if (!B.empty()) {
			original_probT = probT;
			for (int blocker : B) {
				for (int i = 0; i < gT_reverse[blocker].size(); i++) {
					int v = gT_reverse[blocker][i];
					for (int j = 0; j < gT[v].size(); j++) {
						if (gT[v][j] == blocker) {
							probT[v][j] = 0.0;
							break;
						}
					}
				}
			}
		}

		int j = hyperGT.size();//number of CP sets - 当前CP sets的数量
		int num = 0;
		while (num < count)
		{
			ReachableNode.clear();
			vector<vector<int>> sample;
			sample.resize(n);
			vector<int> vis;
			vis.resize(n, 0);
			gen_sample_2(sample, rumorSet, ReachableNode, vis, num);

			sample.push_back(rumorSet);
			tree.init(n, sample);
			tree.go(n);
			
			// 记录当前CP sequence的起始索引
			int start_idx = hyperGT.size();
			vector<int> current_sequence_indices;
			
			for (int i = 0; i < ReachableNode.size(); i++)
			{
				hyperGT.push_back(vector<int>());
				current_sequence_indices.push_back(start_idx + i);
			}
			tree.construct_CPset(n, hyperG, hyperGT, isRumor, j);
			
			// 记录这个CP sequence包含的CP set索引
			CP_sequence_indices.push_back(current_sequence_indices);
			
			num++;
		}

		// 恢复概率
		if (!B.empty()) {
			probT = original_probT;
		}
	}


	void Delete_Node(vector<int> Nodeset)
	{
		for (int node : Nodeset)
		{
			for (int i = 0; i < (int)gT_reverse[node].size(); i++)
			{
				int v = gT_reverse[node][i];
				for (int j = 0; j < (int)gT[v].size(); j++)
				{
					if (gT[v][j] == node)
					{
						probT[v][j] = 0;
						break;
					}
				}
			}
		}
	}

	void AP_BM(InfGraph& g, Argument& arg)
	{
		
		B.clear();
		L1.clear();
		L1_reverse_index.assign(n, vector<int>());

		double mu = 0.01;
		double delta = arg.delta;
		double eta = arg.eta;

		const int V_s_size = (int)Rnode.size();

		
		int eta_ceil = (int)ceil(eta);
		double log_term = log(3.0 * (eta_ceil - 1) / delta) + (eta_ceil - 1) * log(exp(1.0) * n / (eta_ceil - 1));
		double theta_a = (((2.0/3.0) * mu + 2.0) * V_s_size * log_term) / (eta * mu * mu);
		cout<<"sample size: "<<theta_a<<endl;

		size_t target_samples = (size_t)ceil(theta_a);
		while (L1.size() < target_samples) {
			LRR_Gen(1);
		}

		auto [Bp, Bq] = thre_greedy_L1(arg, mu);
		B = Bq; 
	}


	void AP_BM_plus(InfGraph& g, Argument& arg)
	{
		B.clear();
		B_U.clear();
		B_L.clear();
		L1.clear();
		L1_reverse_index.assign(n, vector<int>());
		
		double mu = 0.5;
		double delta = arg.delta;
		double eta = arg.eta;



		double mu_tilde = 1.0 / (3.0 * Rnode.size() - rumorSet.size() + eta);
		double theta_max = calculate_theta_max(arg);

		while (1) {
			double psi_val = Psi(eta, mu, delta / 9.0);
			while (L1.size() < psi_val) {
				LRR_Gen(1); 
			}
			if(L1.size()>=theta_max)
			{
				auto [Bp, Bq] = thre_greedy_L1(arg, mu_tilde); 
				B_U = Bq;
				break;
			}

			// cout<< "L1 size: " << L1.size() << endl;
			auto [Bp, Bq] = thre_greedy_L1(arg, mu); 
			// cout<< "Bp size: " << Bp.size() << ", Bq size: " << Bq.size() << endl;
			if (Bq.size() <= 2 * Bp.size()) {
				double T_val = T_threshold(0, 1, mu/2.0, 2.0 * delta / 9.0);
				
				vector<bool> is_Bq(n, false);
				for (int node : Bq) {
					is_Bq[node] = true;
				}

				int bq_coverage = 0;
				int new_sample_cnt=0;

				while (bq_coverage < T_val) {

					LRR_Gen(1); 
					new_sample_cnt++;
					if (is_lrr_covered_by_blocker(is_Bq, L1.back())) {
						bq_coverage++;
					}
				}
				
				cout<<"estimated performance: "<<Rnode.size() * static_cast<double>(bq_coverage) / new_sample_cnt<<endl;
				cout<<"threshold: "<<(1 + mu/2.0) * eta<<endl;
				if (Rnode.size() * static_cast<double>(bq_coverage) / new_sample_cnt >= (1 + mu/2.0) * eta) {
					B_U = Bq;
					break;
				}
			}
			else {
				// 20. update mu and delta
				mu = mu / sqrt(2.0);
				
			}
			delta = delta / 2.0;
		}
		B=B_U;
	}

	void Update_CP(const std::vector<int>& B) {
		std::vector<bool> isB(n, false);
		for (int blocker : B) {
			isB[blocker] = true;
		}
		
		// 创建临时存储，保存不与B相交的CP sequence
		std::vector<std::vector<int>> temp_hyperGT;
		std::vector<std::vector<int>> temp_CP_sequence_indices;
		
		// 统计需要删除的CP sequence数量
		int cnt = 0;
		for (int seq_idx = 0; seq_idx < CP_sequence_indices.size(); seq_idx++) {
			bool intersect = false;
			// 检查这个CP sequence中的任何一个CP set是否与B相交
			for (int cp_set_idx : CP_sequence_indices[seq_idx]) {
				for (int v : hyperGT[cp_set_idx]) {
					if (isB[v]) {
						intersect = true;
						break;
					}
				}
				if (intersect) break;
			}
			
			if (intersect) {
				// 与B相交，需要重新生成
				cnt++;
			} else {
				// 不与B相交，保留到临时存储
				std::vector<int> preserved_cp_sets;
				for (int cp_set_idx : CP_sequence_indices[seq_idx]) {
					temp_hyperGT.push_back(hyperGT[cp_set_idx]);
					preserved_cp_sets.push_back(temp_hyperGT.size() - 1);
				}
				temp_CP_sequence_indices.push_back(preserved_cp_sets);
			}
		}
		
		// 如果不需要删除任何CP sequence，直接返回
		if (cnt == 0) {
			return;
		}
		
		// 用临时存储替换原有的hyperGT和CP_sequence_indices
		hyperGT = temp_hyperGT;
		CP_sequence_indices = temp_CP_sequence_indices;
		
		// 重新生成cnt个新的CP sequence
		generate_some_CPseq(cnt, B);
	}

	bool intersects_with_rumor(const vector<int>& rr_set) {
		for (int rr_node : rr_set) {
			if (isRumor[rr_node]) {
				return true;
			}
		}
		return false;
	}


	void sample_rr_until_coverage(int target_coverage, vector<vector<int>>& rr_collection, 
	                             int& current_coverage, const vector<int>& blockers = vector<int>()) {
		vector<bool> is_blocker(n, false);
		if (!blockers.empty()) {
			for (int blocker : blockers) {
				is_blocker[blocker] = true;
			}
		}
	
		while (current_coverage < target_coverage) {
			vector<int> new_rr_set;
			generate_one_RR_simple(new_rr_set, is_blocker);  
			rr_collection.push_back(new_rr_set);
			
			if (intersects_with_rumor(new_rr_set)) {
				current_coverage++;
			}
		}
	}


	int remove_covered_rr_sets(vector<vector<int>>& rr_collection, const vector<int>& blockers) {
		vector<bool> is_blocker(n, false);
		for (int blocker : blockers) {
			is_blocker[blocker] = true;
		}
		
		int removed_count = 0;
		for (auto it = rr_collection.begin(); it != rr_collection.end(); ) {
			bool intersect = false;
			for (int v : *it) {
				if (is_blocker[v]) {
					intersect = true;
					break;
				}
			}
			if (intersect) {
				it = rr_collection.erase(it);
				removed_count++;
			} else {
				++it;
			}
		}
		return removed_count;
	}

	void generate_one_RR_simple(vector<int>& target_set, const vector<bool>& is_blocker = vector<bool>()) {
		const auto uStart = sfmt_genrand_uint32(&sfmtSeed) % n;
		unsigned int n_visit_mark = 0, curIdx = 0;
		visit_mark[n_visit_mark++] = uStart; 
		visit[uStart] = true; 
		
		while (curIdx < n_visit_mark) {
			int i = visit_mark[curIdx++]; 
			for (int j = 0; j < (int)gT_reverse[i].size(); j++) { 
				int v = gT_reverse[i][j]; 
				
				// 如果v是blocker，直接跳过
				if (!is_blocker.empty() && is_blocker[v]) {
					continue;
				}
				
				if (visit[v]) continue; 
				double randDouble = sfmt_genrand_real1(&sfmtSeed); 
				if (randDouble > probT_reverse[i][j]) continue; 
				visit[v] = true; 
				visit_mark[n_visit_mark++] = v; 
			}
		}
		for (unsigned int i = 0; i < n_visit_mark; i++) visit[visit_mark[i]] = false;
		
		// 将RR set保存到目标集合中
		target_set.clear();
		for (int i = 0; i < n_visit_mark; i++) {
			target_set.push_back(visit_mark[i]);
		}

	}

	void Heur_BM(InfGraph& g, Argument& arg) {
		double eta = arg.eta;
		double gamma = arg.gamma;
		double delta = arg.delta;
		int theta_h = 10000; // 可调
		
		double T_val = T_threshold(0, 1, gamma, delta);

		B.clear();
		double Lambda = 0;

		// --- 第一阶段：Blocker选择 ---
		g.generate_some_CPseq(theta_h);
		while (Lambda < eta) {
			std::vector<int> coverage(g.n, 0);
			for (const auto& cp_set : g.hyperGT) {
				for (int v : cp_set) {
					coverage[v]++;
				}
			}
			int u = std::max_element(coverage.begin(), coverage.end()) - coverage.begin();
			B.push_back(u);
			Lambda += coverage[u] / (double)theta_h;
			// cout << "Selected blocker: " << u << ", coverage: " << coverage[u] << endl;
			g.Update_CP(B);
			// cout<< "Current Lambda: " << Lambda << endl;
			// cout<<"hperGT size: "<<g.hyperGT.size()<<endl;
		}

		cout<<"Blocker selection completed. Total blockers: " << B.size() << endl;

		// --- 第二阶段：验证 ---
		int r1_coverage = 0;
		sample_rr_until_coverage(T_val, R1, r1_coverage, vector<int>());  // R1采样，B为空集
		
		int r2_coverage = 0;
		sample_rr_until_coverage(T_val, R2, r2_coverage, B);  // R2采样，B为当前Blocker集合


		double current_performance = g.n * static_cast<double>(r1_coverage) / ((1 + gamma) * R1.size()) - 
		                            g.n * static_cast<double>(r2_coverage) / ((1 - gamma) * R2.size());
		
		while (current_performance < eta) {
			std::vector<int> coverage(g.n, 0);
			for (const auto& cp_set : g.hyperGT) {
				for (int v : cp_set) {
					coverage[v]++;
				}
			}
			int u = std::max_element(coverage.begin(), coverage.end()) - coverage.begin();
			B.push_back(u);
			g.Update_CP(B);
			
			// 更新R2：移除被B覆盖的RR set，并补采样
			remove_covered_rr_sets(R2, B);
			

			r2_coverage = 0;
			for (const auto& rr_set : R2) {
				if (intersects_with_rumor(rr_set)) {
					r2_coverage++;
				}
			}
			
			// 补采样R2
			sample_rr_until_coverage(T_val, R2, r2_coverage, B);
			
		
			current_performance = g.n * static_cast<double>(r1_coverage) / ((1 + gamma) * R1.size()) - 
			                     g.n * static_cast<double>(r2_coverage) / ((1 - gamma) * R2.size());
			cout << "Current performance: " << current_performance << endl;
		}
		cout<<"Final Blocker selection completed. Total blockers: " << B.size() << endl;
	}

	// algorithm: Base_BM
	// 生成DFS树：从rumorSet开始，边DFS边构建树
	void generate_DFS_tree()
	{
		SampleG.clear();
		SampleG.resize(n + 1, vector<int>());
		
		// 初始化访问标记
		vector<bool> visited(n + 1, false);
		
		// 从rumorSet开始DFS，边遍历边构建树
		for (auto rumor_node : rumorSet) {
			if (!visited[rumor_node]) {
				visited[rumor_node] = true;
				// 递归DFS构建树
				generate_DFS_tree_dfs(rumor_node, visited);
			}
		}
	}
	
	// 递归DFS构建树的内部实现
	void generate_DFS_tree_dfs(int node, vector<bool>& visited)
	{
	
		for (int i = 0; i < gT[node].size(); i++) {
			int neighbor = gT[node][i];
			
			
			if (probT[node][i] == 0) {
				continue;
			}
		
			if (probT[node][i] >= sfmt_genrand_real1(&sfmtSeed)) {
				// 如果邻居节点还没有被访问过，直接添加到树中
				if (!visited[neighbor]) {
					// 将这条边添加到树中：node -> neighbor
					SampleG[node].push_back(neighbor);
					// 标记邻居为已访问并递归访问
					visited[neighbor] = true;
					generate_DFS_tree_dfs(neighbor, visited);
				}
			}
		}
	}
	
	// 生成多个DFS树并存储到DFS_trees中
	void generate_multiple_DFS_trees(int num_trees)
	{
		DFS_trees.clear();
		
		for (int i = 0; i < num_trees; i++) {
			// 生成一个新的DFS树
			generate_DFS_tree();
			
			// 将生成的树复制到DFS_trees中
			vector<vector<int>> current_tree = SampleG;
			DFS_trees.push_back(current_tree);
		}
	}
	
	// 计算每个节点在所有树中的subtree size平均值（考虑blocker set的pruning）
	vector<double> calculate_average_subtree_sizes(const vector<int>& B)
	{
		vector<double> avg_subtree_sizes(n + 1, 0.0);
		vector<bool> is_blocker(n + 1, false);
		for (int blocker : B) {
			is_blocker[blocker] = true;
		}
		
		for (const auto& tree : DFS_trees) {
			// 计算当前树中每个节点的subtree size
			vector<int> subtree_sizes = calculate_subtree_sizes_in_tree(tree, is_blocker);
			
			// 累加每个节点的subtree size
			for (int i = 0; i <= n; i++) {
				avg_subtree_sizes[i] += subtree_sizes[i];
			}
		}
	
		// 计算平均值
		int num_trees = DFS_trees.size();
		if (num_trees > 0) {
			for (int i = 0; i <= n; i++) {
				avg_subtree_sizes[i] /= num_trees;
			}
		}
		
		return avg_subtree_sizes;
	}
	
	// 计算在给定树中每个节点的subtree size（考虑blocker pruning）
	vector<int> calculate_subtree_sizes_in_tree(const vector<vector<int>>& tree, const vector<bool>& is_blocker)
	{
		vector<int> subtree_sizes(n + 1, 0);
		vector<bool> visited(n + 1, false);
		
		// 从每个rumor节点开始，计算subtree sizes
		for (int rumor_node : rumorSet) {
			if (!visited[rumor_node]) {
				calculate_subtree_size_dfs(rumor_node, tree, is_blocker, visited, subtree_sizes);
			}
		}
		
		return subtree_sizes;
	}
	
	// DFS计算以node为根的subtree size
	int calculate_subtree_size_dfs(int node, const vector<vector<int>>& tree, const vector<bool>& is_blocker, 
								  vector<bool>& visited, vector<int>& subtree_sizes)
	{
		// 如果遇到blocker节点，返回0（pruning）
		if (is_blocker[node]) {
			return 0;
		}
		
		// 如果节点已经被访问过，直接返回已计算的结果
		if (visited[node]) {
			return subtree_sizes[node];
		}
		
		// 标记为已访问
		visited[node] = true;
		
		// 初始化当前节点的subtree size为1（包括自己）
		subtree_sizes[node] = 1;
		
		// 遍历所有子节点，累加它们的subtree size
		for (int child : tree[node]) {
			subtree_sizes[node] += calculate_subtree_size_dfs(child, tree, is_blocker, visited, subtree_sizes);
		}
		
		return subtree_sizes[node];
	}
	
	

	
	
	
	void Base_BM(InfGraph& g, Argument& arg)
	{
		generate_multiple_DFS_trees(10000);
		B.clear();

		vector<double> avg_subtree_sizes = calculate_average_subtree_sizes(B);
		double sum=0;
		while(sum < arg.eta)
		{
			// select the node u with the largest avg_subtree_sizes, and add it to B;
			int best_node = -1;
			double max_subtree_size = 0.0;
			
			for (int i = 0; i <= n; i++) {
				if (isRumor[i]) {
					continue;
				}
				
				if (avg_subtree_sizes[i] > max_subtree_size) {
					max_subtree_size = avg_subtree_sizes[i];
					best_node = i;
				}
			}
			B.push_back(best_node);
			sum += max_subtree_size;
			
			// cout << "Selected blocker: " << best_node << ", subtree size: " << max_subtree_size << ", current sum: " << sum << endl;
			
			// re-compute avg_subtree_sizes due to the change of B
			avg_subtree_sizes = calculate_average_subtree_sizes(B);
		}
	}
	

	

};