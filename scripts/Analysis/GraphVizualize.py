from Visualizer import Products
import pickle
import os

# 
product_path="/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/CCSD(t)/Cl-graph/Results/n-Pentane_iteration_pickles"
root_path=os.path.join(product_path,"root.pickle")
firstiterPath=os.path.join(product_path,"iteration_1.pickle")
seconditerPath=os.path.join(product_path,"iteration_2.pickle")
thirditerPath=os.path.join(product_path,"iteration_3.pickle")

with open(root_path, 'rb') as file:

    root = pickle.load(file)

# firstIterProducts=[]
# secondIterProducts=[]
# thirdIterProducts=[]

with open(firstiterPath, 'rb') as file:
    firstIterProducts = pickle.load(file)

with open(seconditerPath, 'rb') as file:
    secondIterProducts = pickle.load(file)

with open(thirditerPath, 'rb') as file:
    thirdIterProducts = pickle.load(file)
        
print(f"Root: {len(root)} products")
print(f"First Iteration: {len(firstIterProducts)} products")
print(f"Second Iteration: {len(secondIterProducts)} products")
print(f"Third Iteration: {len(thirdIterProducts)} products")
nPentaneProducts=Products(root[0], product1st=firstIterProducts, product2nd=secondIterProducts, product3rd=thirdIterProducts)
nPentaneProducts.printUniqueGraph(product_path,"n-Pentane Reaction Network")