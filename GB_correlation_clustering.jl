using SuiteSparseGraphBLAS
using SuiteSparseGraphBLAS: pair
using MatrixMarket

#implimentation of the MIS in the LAGraph repository
function MIS(A)

    #get outdegree of graph
    n = size(A, 1)
    x = GBVector{Int64}(n; fill = 0)
    degree_vector = *(x, A, (+, pair))
    

    nonsingletons = filter(degree_vector->!isnan(degree_vector), degree_vector)

    candidates = GBVector{Bool}(n; fill=true)
    if nonsingletons != n
        assign!(candidates, degree_vector, true, I=:, n, desc=Descriptor(structural_mask=true))
    end

    val = rand()
    seed = GBVector{Float32}(n; fill=val)

    ncand = filter(candidates->!isnan(candidates), candidates)
    last_ncand = candidates
    n1 = 0.04 * n
    n2 = 0.1 *n

    iset = GBVector{Int64}(n)

    while ncand > 0
        score = seed
        score = emult(score, degree_vector, /)
        ncand = filter(candidates->!isnan(candidates), candidates)
        if ncand < n1
            neighbor_max = *(score, A, (max, first), mask=candidates,
                             desc=Descriptor(structural_mask=true, replace_output=true))
        else
            neighbor_max = *(A, score, (max, first), mask=candidates,
                             desc=Descriptor(structural_mask=true, replace_output=true))
        end

        new_members = eadd(score, neighbor_max, >)
        new_members = select(EQ, new_members, true)
        assign!(iset, 1, I=:, mask=new_members, desc=Descriptor(structural_mask=true))
        assign!(candidates, 0, I=:, mask=new_members, desc=Descriptor(structural_mask=true))
        candidates = select(EQ, candidates, 0)

        ncand = filter(candidates->!isnan(candidates), candidates)
        if ncand == 0
            break
        end

        n_new_members = filter(new_members->!isnan(new_members), new_members)
        if n_new_members < n2
            new_members = *(new_members, A, (ANY, one), mask=candidates,
                            desc=Descriptor(structural_mask=true, replace_output=true))
        else
            new_members = *(A, new_members, (ANY, one), mask=candidates,
                            desc=Descriptor(structural_mask=true, replace_output=true))
        end

        assign!(candidates, 0, I=:, mask=new_members, desc=Descriptor(structural_mask=true))
        candidates = select(EQ, candidates, 0)
        assign!(seed, seed, I=:, mask=candidates, desc=Descriptor(structural_mask=true))

        last_ncand = ncand
        val = rand()
        seed = GBVector{Float32}(n; fill=val)
    end

    return iset
        
end

function CC_BinaryOp(pivot, neighbor)

    if neighbor >= 0 #say w_plus is greater than zero for this purpose
        return pivot #we can take this node into our cluster
    else
        return typemax(Int32) #identity for the min
    end
    
end


function correlation_clustering(A)

    # get set of vertices v
    # get pivots based off of the MIS run on the graph 
    # use a mxv to get clusters
    # * operator takes the j vertices surrounding it
    # + operator deals with any two clusters that have a vertex connected to it, from the C4/cluster wild paper, it is done with a min op
    # output vector is CC(i) = j, use this as a mask for any iterations after it
    # remove the pivot vertices from v

    #op = BinaryOp(CC_BinaryOp)
    n = size(A, 1)
    clusters = GBVector{Int64}(n)
    
    pivots = MIS(A)
    assign!(clusters, pivots, I=:, accum=secondi)

    clusters = *(pivots, A, (CC_BinaryOp, min), mask=pivots, desc=Descriptor(structural_mask=true, complimented_mask=true)) #mxv to get neighboring nodes for all pivots

    return clusters #clusters(i) = cluster/pivot id
    
end

function GB_correlation_clustering()

    A = MatrixMarket.mmread("./data/bcsstk01.mtx")
    clusters = correlation_clustering(A)
    print(clusters)
    
end

GB_correlation_clustering()

