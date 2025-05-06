module purge <br>
module load Miniforge3/24.3.0-0 <br>
module load CUDA/12.4.0 <br>
module load cuDNN/8.9.7.29-CUDA-12.4.0 <br>
conda create -n evo2 python=3.11 pip <br>
conda activate evo2 <br>
git clone --recurse-submodules git@github.com:ArcInstitute/evo2.git <br>
cd evo2 <br>
vim vortex/Makefile   # Comment out line 10 <br>
pip install torch <br>
pip install transformer_engine[pytorch] <br>
pip install .