# The following code will assign 4 to 5 students per Project
# Given that there are 69 students doing the ICA, 13 teams will have 5 members and one team will have 4 members
### Pseudocode ###
"""
RandomGroupAssignment(Students, Projects, NumberOfGroups)
1   OriginalOrder ← mapping from each project to its original position # For final output
2   SHUFFLE Students # Randomize student assignment
3   SHUFFLE Projects # Randomize project assignment so that projects have an equal chance
4                    # of receiving a larger or smaller group
5   CREATE empty mapping Groups
6   # Distribute students cyclically among the project groups to achieve:
7   # Group 1: students 0, 14, 28, 42, 56, ...
8   # Group 2: students 1, 15, 29, 43, 57, ...
9   # Group 3: students 2, 16, 30, 44, 58, ...
10  # ...
11  For i ← 0 to NumberOfGroups - 1:
12      Groups[Projects[i]] ← empty list
13      For j ← i to length(Students) - 1 by NumberOfGroups:
14          append Students[j] to Groups[Projects[i]]
15  # Restore the original project order for presentation
16  SortedProjects ← SORT keys of Groups
17                   according to OriginalOrder
18  For EACH Project in SortedProjects:
19      OUTPUT Project, Groups[Project]

"""


import random

students=[
#"Yuan Zihan",
#"Zhou Congtai",
"Xu Chengzhong",
#"Zhang Xinyue",
"Li Zongzheng",
"He Weiran",
"Wang Jiayi",
"Lai Dianyu",
"Li Muxuan",
"Zhang Xinyu",
"Li Jiaze",
"Cui Lizi",
"Kang Yizheng",
"Xu Qiufan",
"Yang Haoran",
"Cheng Xinyi",
"Chen Zhejiong",
"Liang Zhiyuan",
"Chen Xinrui",
"Xu Shurui",
"Zheng Bowen",
"Lin Peiyu",
"Lai Jingyuan",
"Tang Haocheng",
"Shou Hanyu",
"Zhang Feiyang",
"Mao Hanyang",
"Yu Chenzi",
"Shen Yiqing",
"Li Yue",
"Shen Yiyang",
"Jiang Qijing",
"Huang Yunzi",
"Wang Yuming",
"Xiang Yingzhe",
"Li Yilin",
"Yao Renbo",
"Wang Liwei",
"Chen Qiyang",
"Liu Yinuo",
"Sha Rui",
"Lin Xuanwei",
"Chen Xuanzhu",
"Zhou You",
"Chen Yimeng",
"Ben Zihan",
"Zhai Dongting",
"Tang Wanling",
"Ye Xiaoyu",
"Lü Boyun",
"Wu Shaoran",
"Xu Shuwei",
"Chen Kailin",
"Liu Tongtong",
"Liu Zhuohan",
"Zhou Jingyi",
"Wang Pengji",
"Wang Weifan",
"Xu Tianrun",
"Song Ziyang",
"Su Shen",
"Zou Ruizhi",
"Zhang Jiarui",
"Ju Tianze",
"Guo Yijiang",
"Ding Chenyang",
"Lin Yiran",
"Zhao Yafei",
"Tang Yiru",
"Fang Yingbo",
"Zhang Sentao",
"Hao Ziteng"
]

projects = [
    "Project 1. Conservation Score for Protein Multiple Sequence Alignments             ",
    "Project 2. Cophylogenetic analysis                                                 ",
    "Project 3. Synteny-Based Plasmid Clustering                                        ",
    "Project 4. Protein loop predictor                                                  ",
    "Project 5. Detecting Population Genetic Signals Using Tajimas D                    ",
    "Project 6. Sequence Similarity Based Clustering of T Cell Receptors                ",
    "Project 7. Discovery of Antigen Associated Motifs in T Cell Receptor Sequences     ",
    "Project 8. Fast Similarity Search in T Cell Receptor Sequence Databases            ",
    "Project 9. Temporal Tracking and Change Point Detection of T Cell Receptor Clones  ",
    "Project 10. Prediction of Drug-Target Interactions Using Graphs                    ",
    "Project 11. Time-Series Clustering of Gene Expression Trajectories                 ",
    "Project 12. Phylogenetic Tree-Based Clustering of Paralogous Gene Families         ",
    "Project 13. Phylogenetic Scope-Based CRISPR Guide RNA Design                       ",
    "Project 14. Prediction of Potential Phosphorylation Sites Based on Solvent Exposure"
]

def make_random_groups(students, projects, number_of_groups):
    # Keep original order
    original_order = {p: i for i, p in enumerate(projects)}
    # Shuffle the list of students
    random.shuffle(students)
    # Shuffle the list of projects. To give equal chance to have a project with less students
    random.shuffle(projects)
    # Create the groups
    all_groups = {}
    for index in range(number_of_groups):
        group = students[index::number_of_groups]
        all_groups[projects[index]] = group 
    # Sort and display groups
    for project in sorted(all_groups, key=lambda p: original_order[p]):
        print(f"✨{project}✨: {' / '.join(all_groups[project])}")
        
make_random_groups(students, projects, 14)
