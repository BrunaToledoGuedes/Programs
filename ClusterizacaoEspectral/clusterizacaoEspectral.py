#!C:\python27\python.exe
# coding=utf-8
from __future__ import division
from datetime import datetime
import math
import random
import argparse
import numpy
import sys
import time
import matplotlib.pyplot as plt
import matplotlib as mpl
import scipy
import numpy as np
import psutil
import os
import threading
import tracemalloc
from sklearn.metrics import pairwise_distances
from eigenmap import LE
#ignorando warning
#https://docs.scipy.org/doc/numpy-1.10.1/release.html
import warnings
warnings.simplefilter("ignore", np.ComplexWarning)

plotly = False
try:
    import plotly
    from plotly.graph_objs import Scatter, Scatter3d, Layout
except ImportError:
    print ("INFO: Plotly is not installed, plots will not be generated.")



    
def main():
 
    parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    parser.add_argument("-n", "--numberOfSTAs", help="number of STAs in the simulation", type=int, default=100)
    parser.add_argument("-g", "--numberOfGroups", help="number of RAW grous in the simulation", type=int, default=1)
    parser.add_argument("-x", "--RSSIX", help="--", type=int, default=0)
    parser.add_argument("-W", "--scenarioWidth", help="width of the area used for positioning nodes in m", type=int, default=1000)
    parser.add_argument("-H", "--scenarioHeight", help="height of the area used for positioning nodes in m", type=int, default=1000)
    parser.add_argument("-p", "--power", type=str, help="power", default=None)
    parser.add_argument("-c", "--coord", type=str, help="coord", default=None)
    parser.add_argument("-gf", "--groupfile", type=str, help="coord", default=None)

    ### inicializando variaveis
    global powerX, rodada, rodada_conta, bolinhas_restantes, bolinha_nivel_anterior, clusters, args, points, num_clusters, num_points, cutoff, power, eigenvectors, p_enlace, sortAutovals, nodes_autovec, limK, points_coord, soma_autovetor, m_adjacencia, coord_array, Final_clusters, rssi
    powerX=[]
    rodada = 0
    bolinhas_restantes = 0
    bolinha_nivel_anterior = 0
    rodada_conta = 0
    args = parser.parse_args()
                    

    bolinhas_restantes = restantes(args.numberOfGroups)    
    
    # How many points are in our dataset?
    num_points = int(args.numberOfSTAs)

    # For each of those points how many dimensions do they have?
    # Note: Plotting will only work in two or three dimensions
    dimensions = 2   #largura e altura

    # Bounds for the values of those points in each dimension
    lower = args.scenarioWidth
    upper = args.scenarioHeight # metros

    # The K in k-means. How many clusters do we assume exist?
    #   - Must be less than num_points
    num_clusters = args.numberOfGroups

    # When do we say the process has 'converged' and stop updating clusters?
    cutoff = 0.0000001  #0.01  # 1^-25
     
    power=[]
    p_enlace = -70

    eigenvectors = []
    columns = []
    nodes_autovec = []
    limK = num_clusters
    points_coord = []
    soma_autovetor = []
    base=[] 
    Final_clusters=[]

    # criando lista com os terminais ocultos
    fr = open(args.power, 'r')
    for line in fr: 
        linha=[]
        id, a, b, c = line.split(' ')
        linha.append(Power(int(a)-1,int(b)-1,c))
        if float(c) <= float(p_enlace):
           power.append(linha)
           if float(b) > float(a):
              powerX.append(id)  

    m_adjacencia = numpy.zeros((num_points, num_points))
    for xsoma in range(num_points):
        soma_autovetor.append(0.000000)
        
    t19 = time.time()    
    ### base inicial - leitura do arquivo texto rssi
    
    fr = open(args.power, 'r')
    for line in fr: 
        id, a, b, c = line.split(' ')
        if(int(a) > 0) and (int(b) > 0):
          base.append(line)
          #print("base", base)
    
    ### leitura da matriz de valores de rssi
    rssi = numpy.zeros((num_points, num_points)) 
    #print("#################### rssi", rssi)    
    for line in base: 
        id, a, b, c = line.split(' ')
        if(int(a) > 0) and (int(b) > 0):
            rssi.itemset((int(a)-1,int(b)-1), (float(c)))


    gerar_clustering_data(rssi, num_clusters) 
  
    
    t20 = time.time()
    tempoExec = t20 - t19

    nodes = [*range(num_points)]

    mem_before = process.memory_info().rss  
    t99 = time.perf_counter()     
    


    clusters_unbalanced = creationGroups(1, nodes)
    

    if restantes(num_clusters) > 0:
        for rodada in range(restantes(num_clusters)):
     
            maximum = 0
            posicao = 0
            for i, l in enumerate(clusters_unbalanced):
                maximum = max(maximum, len(l))
                if (maximum == len(l)):
                    posicao = i
            nodes = []
            for n in clusters_unbalanced[posicao]:
                nodes.append(n[1])          
            cluster_exploded = creationGroupsRemain(rodada, nodes)
            clusters_unbalanced.remove(clusters_unbalanced[posicao])
            clusters_unbalanced.append(cluster_exploded[0])
            clusters_unbalanced.append(cluster_exploded[1])
            
            
    t100 = time.perf_counter()
    mem_after = process.memory_info().rss

    print("\n===== AGRUPAMENTO =====")
    print("Tempo agrupamento: %.6f s" % (t100 - t99))
    print("RSS diff: %.2f MB" % ((mem_after - mem_before)/(1024*1024)))
    print("RSS total: %.2f MB" % (mem_after/(1024*1024)))        

    if args.coord != None:
        f = open(args.coord, 'r')
        coord_array = []
        for line in f: 
            id, largura, altura = line.split(' ')
            altura = altura.replace('\n','')
            points_coord.append(Point([float(largura), float(altura)], id))
            points_coord.append(Point([float(largura), float(altura)], id))
            coord_array.append(line)
        points_coord = points_coord[0:]
        n=1 
        print('coord_array coordinate')
    else:    
        f = open(args.groupfile, 'r')
        coord_array = []
        coord_array.append('ap 140.0 140.0\n')
        for line in f: 
            grupo, largura, altura, id, lixo = line.split(' ')            
            altura = altura.replace('.00','')
            largura = largura.replace('.00','')
            altura = altura.replace('[','')
            largura = largura.replace('[','')
            altura = altura.replace(']','')
            largura = largura.replace(',','')
            largura = largura.replace(']','')
            points_coord.append(Point([float(largura), float(altura)], id))
            points_coord.append(Point([float(largura), float(altura)], id))
            coord_array.append(id+' '+largura+' '+altura+'\n')
        points_coord = points_coord[0:]
        n=1 

    
    

    f.close
    
    #Post-Processing

    t5 = time.time()
    
    clusters_balanced, conta_troca = post_processing(num_points, num_clusters, clusters_unbalanced)
    nos_cluster = 0     

    t6 = time.time() 
    tempoExec = t6 - t5

    
    t12 = time.time()

    gf = open('groupFile.txt', 'w')
    for iz, cz in enumerate(clusters_balanced): 
        for pz in cz:
            for p in coord_array: 
                id, largura, altura = p.split(' ')

                if id != 'ap':
                    if(int(id) == int(pz[1]+1)):
                        altura = altura.replace('\n','')
                        gf.write(str(iz) + ' [' + str(largura) + '.00, ' + str(altura) + '.00] ' + str(id) + '\n' )
                        break

    t13 = time.time()
    tempoExec = t13 - t12

def creationGroups(rodada, nodes):

    import time
    import numpy as np
    global bolinha_nivel_anterior, bolinhas_restantes, rodada_conta

        
    t23 = time.time()
    t29 = time.time()

    if(rodada < num_clusters):



        points = SpectralAlgorithm(num_clusters, nodes, cutoff)


        # Parte 2 - Dividir os grupos considerando os autovetores negativos e positivos
        if(len(nodes) > 1):


           tbbb1 = time.time()
           positivo, negativo = divisionEigenvectors(points)
           tbbb2 = time.time()
 
        else:
           positivo = points
           negativo = []
        nos_positivos = []
        for p in positivo:
            nos_positivos.append(p[1])
        nos_negativos = []
        for n in negativo:
            nos_negativos.append(n[1])      

        rodada = rodada * 2
     
        if(rodada == num_clusters - restantes(num_clusters)): 
               Final_clusters.append(negativo)
               Final_clusters.append(positivo)

        base_negativa = creationGroups(rodada, nos_negativos)
        base_positiva = creationGroups(rodada, nos_positivos)
    
  
    return Final_clusters

def creationGroupsRemain(rodada, nodes):

    t23 = time.time()
    t29 = time.time()
    points = SpectralAlgorithm(num_clusters, nodes, cutoff)

    # Parte 2 - Dividir os grupos considerando os autovetores negativos e positivos
    if(len(nodes) > 1):
       positivo, negativo = divisionEigenvectors(points)
    else:
       positivo = points
       negativo = []

    t30 = time.time()
    tempoExec = t30 - t29

    # Cria base rssi positiva e negativa
    t27 = time.time()
    nos_positivos = []
    #nos_positivos: são somente os nós que estão associados aos autovetores positivos
    for p in positivo:
        nos_positivos.append(p[1])

    nos_negativos = []
    for n in negativo:
        nos_negativos.append(n[1])

    t28 = time.time()
    tempoExec = t28 - t27


    exploded = []

    exploded.append(negativo)
    exploded.append(positivo)

    t24 = time.time()
    tempoExec = t24 - t23   
    return exploded


def divisionEigenvectors(points):
    t14 = time.time()
    positivo = []
    negativo = []
    #Separa os nós nos grupos com base nos autovetores
    for iz, cz in enumerate(points):
        if float(cz[0][0]) > 0:
           positivo.append(cz)
        else:
           negativo.append(cz)
    
    t15 = time.time()
    tempoExec = t15 - t14

    return positivo, negativo
    

def SpectralAlgorithm(num_clusters, nodes, cutoff):   
    t25 = time.time()
    global m_adjacencia
    m_adjacencia = rssi[numpy.ix_(nodes, nodes)]
    
	#Generating Degree Matrix
    m_grau = numpy.zeros((len(nodes), len(nodes)))
    for x in range(len(nodes)):
        i = 0
        for y in range(len(nodes)):
            i = i + m_adjacencia.item((x,y))
        m_grau.itemset((x,x),i)    

    #Generating Laplacian matrix
    m_laplaciana = numpy.subtract(m_grau,m_adjacencia)
    t26 = time.time()
    tempoExec = t26 - t25
    
    t21 = time.time()

	#Calculating eigenvector and eigenvalue
    global autovals, autovecs  #, iMenor
    #autovals, autovecs = numpy.linalg.eigh(m_laplaciana)
    autovals, autovecs = scipy.sparse.linalg.eigs(m_laplaciana, k=1, which='SR')
    autovals, autovecs = scipy.sparse.linalg.eigs(m_laplaciana, k=1, which='SR')


    power_temp=[]    
   
    sortAutovals = autovals.copy()    

    points = []     
    pre_points = list(autovecs)  
     
    # Faz a associação dos nós com seus respectivos autovetores 
    for iz, cz in enumerate(pre_points): 
        linha = []
        linha.append(cz)
        linha.append(nodes[iz])
        points.append(linha)
    t22 = time.time()
    tempoExec = t22 - t21
    return points
    
def post_processing(num_points, num_clusters, clusters):
    conta_troca = 0
    qtd_ideal = int(num_points/num_clusters)  #num_clusters
    looping = 0
    t21 = time.time() 
    doador_cluster, receptor_cluster = cluster_doador_receptor(clusters, qtd_ideal)
    t22 = time.time() 
    tempoExec = t22 - t21
    for receptor in receptor_cluster:    
       eleito = True  
       qtd_nos_receptor = qtdNodes(clusters, receptor) 
       t11 = time.time()
       qtd_nos_doador = 0
       while (qtd_nos_receptor < qtd_ideal):
           for doador in doador_cluster:    
              qtd_nos_doador = qtdNodes(clusters, doador)                    
              if (qtd_nos_doador > qtd_ideal): 
                 # se o nó for terminal oculto retorna False
                 # se não for oculto, transfere o nó do doador para o receptor
                 eleito, conta_troca = foiEleito(doador, receptor, clusters, qtd_ideal, conta_troca)
                 if (eleito == True):
                     qtd_nos_receptor = qtd_nos_receptor + 1
                     break

                 
           if (eleito == False or qtd_nos_doador <= qtd_ideal):
               break
              
    list_hiddens(clusters)
    return clusters, conta_troca

def foiEleito(doador, receptor, clusters, qtd_ideal, conta_troca):
    for izd, czd in enumerate(clusters):  # nodes of the larger cluster - doador
       if izd == doador:
          for izr, czr in enumerate(clusters): # smaller cluster - receptor
              if izr == receptor:
                 for iddoador, pzd in enumerate(czd):  # nodes of the larger cluster
                     eleito = True
                     qtd = qtdNodes(clusters, izr)
                     if qtd < (qtd_ideal):  # The cluster is below the ideal amount
                        for idreceptor, pzr in enumerate(czr): # smaller cluster nodes 
                            if rssi[pzd[1]][pzr[1]]-args.RSSIX < p_enlace:
                               eleito = False
                               break
                        if (eleito == True):
                           clusters[izr].append(czd[iddoador])
                           del(clusters[izd][iddoador])
                           conta_troca += 1                          
                           break  # if it was elected it leaves out of the for and if it is zero then it leaves too, to get a new larger node      
          if (eleito == True):
                break

    return eleito, conta_troca

def list_hiddens(clusters):
    global rssi, p_enlace
    
    oculto = 0
    
    for iz, cz in enumerate(clusters):
        ocultoC = 0
        
        for i in range(len(cz)):
            for j in range(len(cz)):
                
                if i == j:
                    continue
                
                no_i = cz[i][1]   # índice já é 0-based
                no_j = cz[j][1]
                if rssi[no_i][no_j] < p_enlace:
                    oculto += 1
                    ocultoC += 1
        
        print("Ocultos direcionados no cluster", iz, "->", ocultoC)
    
    print("Total direcionado:", oculto)
    print("Total pares (modelo):", oculto / 2)


def e_hiddens(clusters):
    oculto = 0
    for iz, cz in enumerate(clusters):
       for pz in cz.points:
           #print("pz", pz)
           for izy, czy in enumerate(clusters):
             if iz == izy: 
               for pzy in czy.points:
                   if pz.coordOriginal != pzy.coordOriginal:
                      idX = str(pz.coordOriginal) + '->' + str(pzy.coordOriginal)
                      if idX in powerX:
                         oculto = oculto + 1
                         eleito = True
                         for outro_iz, outro_cz in enumerate(clusters):
                             if outro_iz != iz:
                                eleito = True
                                for outro_pz in outro_cz.points:
                                    idX = str(outro_pz.coordOriginal) + '->' + str(pzy.coordOriginal)
                                    if idX in powerX:
                                       oculto = oculto + 1
                                       eleito = False
                                       break
                                if eleito == True:
                                   cz.points.remove(pzy)
                                   outro_cz.points.append(pzy)
                                   clusters[izy].updatePosProcessamento(czy.points)
                                   clusters[outro_iz].updatePosProcessamento(outro_cz.points)
                                   break										   

    return clusters
         
def contaNodes(clusters):
    for iz, cz in enumerate(clusters):
       contaNo = 0
       for pz in cz:
           contaNo = contaNo + 1



def cluster_doador_receptor(clusters, qtd_ideal):
    contador = 0
    doador = []
    receptor = []
    for iz, cz in enumerate(clusters):
        contador = 0
        #print('aqui', iz, cz)
        for pz in cz:
            contador = contador + 1
        if (contador < qtd_ideal):
            receptor.append(iz)
        if (contador > qtd_ideal):
            doador.append(iz)
    return doador, receptor 

def qtdNodes(clusters, cluster):
    nos_cluster = 0
    contador = 0
    for iz, cz in enumerate(clusters):
        for pz in cz:
            if (cluster == iz):
               contador = contador + 1
    return contador 




#############################################################################
# Classes
class Power(object):

    def __init__(self, a, b, c):
        self.a=a
        self.b=b
        self.c=c

    def getA(self):
        return self.a

    def getB(self):
        return self.b

    def getC(self):
        return self.c

class Point(object):
    '''
    A point in n dimensional space
    '''
    def __init__(self, coords, coordOriginal):
        '''
        coords - A list of values, one per dimension
        '''
        if coordOriginal != 'ap':
           self.posicao_original = (coordOriginal)
        self.coords = coords
        self.n = len(coords)
        self.coordOriginal = coordOriginal # contains the node number - original position in the coordinate list
    def __repr__(self):
        return str(self.coords)

    def getCoord(self, n):
        return self.coords[n]

    def getCoords(self):
        return self.coords

    def getCoordOriginal(self):
        return self.coordOriginal

    def setCoord(self, n, c):
        self.coords[n] = c
        return
        

        
         
def plotClusters(data, dimensions):
    '''
    This uses the plotly offline mode to create a local HTML file.
    This should open your default web browser.
    '''
    if dimensions not in [2, 3]:
        raise Exception("Plots are only available for 2 and 3 dimensional data")

    #From itertools import chain
    #Convert data into plotly format.
    traceList = []
    tabela = []
    for i, c in enumerate(data):
        # Get a list of x,y coordinates for the points in this cluster.
        cluster_data = []
        zz = []

        texto = []
        for z in c:
            bc = []
            #cluster_data.append(z.coords)
            a,b,c = coord_array[z[1]+1].split(' ')
            c = c.replace('\n','')
            bc.append(int(b))
            bc.append(int(c))
            zz.append(bc)
            cluster_data = zz #z.coords
            texto.append(soma_autovetor[int(a)-1])
        #cluster_data = list(chain(*cluster_data))
        trace = {}
        itemTuple = ()
        centroid = {}

        if dimensions == 2:
            # Convert our list of x,y's into an x list and a y list.
            ij = []
            
            for j in cluster_data:
                ij.append(j) 
                
            trace['x'], trace['y'] = zip(*ij)
            plt.annotate("B (0,0)", xy=(0,0), xytext=(26,7))
            trace['hovertext'] = texto
            trace['mode'] = 'markers'
            trace['marker'] = {}
            trace['marker']['symbol'] = i
            trace['marker']['size'] = 12
            trace['name'] = "Cluster " + str(i)
            traceList.append(Scatter(**trace))
            traceList.append(Scatter(**centroid))  
        
    title = "K-means clustering with %s clusters and %s limK" % (str(len(data)), str(limK))
    plotly.offline.plot({
        "data": traceList,
        "layout": Layout(title=title),
    })

def restantes(nc):
    # nc = numero de clusters   
    # obter a menor potencia de 2 de acordo com o numero de clusters
    #   exemplo: 7 clusters  => a potencia mais proxima é 4
    #   exemplo: 10 clusters  => a potencia mais proxima é 8
    #   exemplo: 20 clusters  => a potencia mais proxima é 16
    i = 0
    potencia_mais_proxima = 0
    calculo = 0
    for i in range(nc):
      #print("i ######", i)
      if(isPowerOfTwo(i)):
         potencia_mais_proxima = i;
         if (nc >= 2) and (nc < potencia_mais_proxima * 2):
            calculo = nc - potencia_mais_proxima


    return calculo
 
# Function to check if x is power of 2
def isPowerOfTwo(nc):
    if (nc == 0):
        return False
    while (nc != 1):
            if (nc % 2 != 0):
                return False
            nc = nc // 2
             
    return True



 
def gerar_clustering_data(rssi, num_clusters, filename="clustering.data"):
    num_nos = len(rssi)
    limiar_enlace = -70

    with open(filename, "w") as f:
        f.write(f"param n := {num_nos};\n")
        f.write(f"param k := {num_clusters};\n\n")
        f.write("param o :=\n")

        for no_i in range(num_nos):
            for no_j in range(num_nos):

                if no_i == no_j:
                    valor = 0
                else:
                    valor = 1 if rssi[no_i][no_j] < limiar_enlace else 0

                f.write(f"[{no_i+1},{no_j+1}] := {valor}\n")

        f.write(";\n")


peak = 0
process = psutil.Process(os.getpid())

def monitor():
    global peak
    while running:
        mem = process.memory_info().rss
        peak = max(peak, mem)
    
    
    
if __name__ == "__main__":
    

    main()

    

