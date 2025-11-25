"""
Purpose: to make composition config for read sim. 
    - Output .yaml file located in data/1.sim_inputs/composition_config.yaml

Nhi N Vo - 11/20/24
"""
import yaml
import pandas as pd 
from pathlib import Path 

def main():   
    # list of percentage of Synechococcus 
    syn_ratios = [99.9, 99.8, 99.7, 99.6, 99.5, 99, 95, 90, 80, 75, 70, 65, 60, 55, 50]

    # loop through each Syn percent and make sample composition 
    composition_config = {}  # dict to store samples 
    for syn_ratio in syn_ratios:
        pro_ratio = round(100 - syn_ratio, 1)

        fname = f"{syn_ratio}_Syn_{pro_ratio}_Pro"

        composition_config[fname] = {
            'Synechococcus': syn_ratio, 
            'Prochlorococcus': pro_ratio,
        }

    # save to YAML file
    Path('data').mkdir(parents=True, exist_ok=True)

    with open('data/composition_config.yaml', 'w') as file:
        yaml.dump(composition_config, file, default_flow_style=False)
    
main()