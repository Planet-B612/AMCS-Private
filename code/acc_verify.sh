dataset=("facebook" "epinions" "livejournal" "dblp" "youtube")
seed_num=500
MC_round=100000
eta=20000
eps=0.1

dataset_No=1
./run -dataset_No $dataset_No -seed_num $seed_num -MC_round $MC_round -eps_for_verification $eps -eta_for_verification $eta |tee -a ./log/${dataset[$dataset_No]}.log

dataset_No=2
./run -dataset_No $dataset_No -seed_num $seed_num -MC_round $MC_round -eps_for_verification $eps -eta_for_verification $eta|tee -a ./log/${dataset[$dataset_No]}.log

dataset_No=3
./run -dataset_No $dataset_No -seed_num $seed_num -MC_round $MC_round -eps_for_verification $eps -eta_for_verification $eta|tee -a ./log/${dataset[$dataset_No]}.log

dataset_No=4
./run -dataset_No $dataset_No -seed_num $seed_num -MC_round $MC_round -eps_for_verification $eps -eta_for_verification $eta|tee -a ./log/${dataset[$dataset_No]}.log