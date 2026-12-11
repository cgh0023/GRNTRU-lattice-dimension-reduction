# GRNTRU-lattice-dimension-reduction
论文“基于环同态的群环 NTRU 格维数约减攻击”中两类群环实验脚本，论文已被《密码学报》接收，待正式发表。
***
Z[x,y]/(x^{N_1}+1,y^{N_2}+1)对应数据由"Table2"文件夹内sage脚本运行并得出。脚本运行需要FPLLL库支持。

遍历搜索阶段（对应论文算法一 Step 7–18）在 N2=4 参数下的脚本采用如下实现方式：

（1）对循环遍历进行多线程并行搜索

（2）提前剪枝，f只需判断是否全为-1,0,1，否则continue

（3）存储偏移多项式x^bf_i，避免额外计算

（4）等效解判定：遍历过程中若f中1的个数为df，-1个数为df-1，可以说明得到了x^nf，然后即可f乘以x^(-n)恢复f。

数据与脚本的对应关系如下：

(N1,N2)=(32,2)  通用：NTRUXYPowerTwoDirectlyN322.sage 改进：NTRUXYPowerTwoN322.sage

(N1,N2)=(32,4)  通用：NTRUXYPowerTwoDirectlyN324.sage 改进：NTRUMULTITHREADwithOptN24N324.sage

(N1,N2)=(64,2)  通用：NTRUXYPowerTwoDirectlyN642.sage 改进：NTRUXYPowerTwoN642.sage

(N1,N2)=(64,4)  通用：NTRUXYPowerTwoDirectlyN644.sage 改进：NTRUMULTITHREADwithOptN24N644.sage

(N1,N2)=(128,2)  通用：NTRUXYPowerTwoDirectlyN1282.sage 改进：NTRUXYPowerTwoN1282.sage
***
Z<x,y>/(x^N+1,y^2-1,yx-x^{2N-1}y)对应数据由"Table3"文件夹内sage脚本运行并得出。脚本运行需要FPLLL库支持。

①通用攻击实验时间数据由inversePowerTwo.sage运行得出。

②改进攻击实验时间数据由inversePowerTwodirect.sage运行得出。

③对于不同参数N，q，只需修改代码中n与q的数值。

④N=32,64时, BKZ的block设为15，即代码中调用fplll时加入参数-b 15

⑤N=128时, BKZ的block设为20，即代码中调用fplll时加入参数-b 20

⑥对于N=128的通用攻击，由于格维数较大，fplll需设置自定义精度，加入参数-f mpfr -p 140



