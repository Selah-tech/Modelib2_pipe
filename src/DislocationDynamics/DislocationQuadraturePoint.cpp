/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

//Implements non-uniform open quadrature rule

#ifndef model_DislocationQuadraturePoint_cpp_
#define model_DislocationQuadraturePoint_cpp_

#include <DislocationQuadraturePoint.h>
#include <DislocationSegment.h>


namespace model
{

    template<int dim>
    DislocationQuadraturePoint<dim>::DislocationQuadraturePoint(const LinkType& parentSegment,
                                                                const int& q,const int& qOrder,
                                                                const MatrixNcoeff& SFCH,
                                                                const MatrixNcoeffDim& qH) :
    /* init */ sourceID(parentSegment.source->sID)
    /* init */,sinkID(parentSegment.sink->sID)
    /* init */,qID(q)
    /* init */,abscissa(QuadratureDynamicType::abscissa(qOrder,qID))
    /* init */,weight(QuadratureDynamicType::weight(qOrder,qID))
    /* init */,SF(QuadPowDynamicType::uPow(qOrder).row(qID)*SFCH)
    /* init */,r(SF*qH)
    /* init */,ru(QuadPowDynamicType::duPow(qOrder).row(qID)*SFCH.template block<Ncoeff-1,Ncoeff>(1,0)*qH)
    /* init */,j(ru.norm())
    /* init */,rl(j > FLT_EPSILON ? (ru/j).eval() : VectorDim::Zero())
    /* init */,dL(j*weight)
    /* init */,stress(MatrixDim::Zero())
    /* init */,pkForce(VectorDim::Zero())
    /* init */,stackingFaultForce(VectorDim::Zero())
    /* init */,lineTensionForce(VectorDim::Zero())
    /* init */,velocity(VectorDim::Zero())
    /* init */,elasticEnergyPerLength(0.0)
    /* init */,coreEnergyPerLength(0.0)
    /* init */,inclusionID(-1)
    /* init */,slipVectors(std::make_pair(VectorDim::Zero(),VectorDim::Zero()))
    /* init */,cCD(Eigen::Matrix<double,1,ClusterDynamicsParameters<dim>::mSize>::Zero())
    /* init */,cDD(Eigen::Matrix<double,1,ClusterDynamicsParameters<dim>::mSize>::Zero())
    /* init */,selfClimbV(Eigen::Matrix<double,dim,ClusterDynamicsParameters<dim>::mSize>::Zero())
    /* init */,concentrationV(VectorDim::Zero())
    /* init */,concentrationVFit(VectorDim::Zero())
    {
        if(parentSegment.network().inclusions())
        {
            for(const auto& inclusion : parentSegment.network().inclusions()->eshelbyInclusions())
            {// Add EshelbyInclusions stress
                if(inclusion.second->contains(r))
                {
                    inclusionID=inclusion.second->sID;
                    break;
                }
            }
        }
    }

    template<int dim>
    DislocationQuadraturePoint<dim>::DislocationQuadraturePoint(const size_t sourceID_in,
                                                                const size_t sinkID_in,
                                                                const int& q,const int& qOrder,
                                                                const MatrixNcoeff& SFCH,
                                                                const MatrixNcoeffDim& qH) :
    /* init */ sourceID(sourceID_in)
    /* init */,sinkID(sinkID_in)
    /* init */,qID(q)
    /* init */,abscissa(QuadratureDynamicType::abscissa(qOrder,qID))
    /* init */,weight(QuadratureDynamicType::weight(qOrder,qID))
    /* init */,SF(QuadPowDynamicType::uPow(qOrder).row(qID)*SFCH)
    /* init */,r(SF*qH)
    /* init */,ru(QuadPowDynamicType::duPow(qOrder).row(qID)*SFCH.template block<Ncoeff-1,Ncoeff>(1,0)*qH)
    /* init */,j(ru.norm())
    /* init */,rl(j > FLT_EPSILON ? (ru/j).eval() : VectorDim::Zero())
    /* init */,dL(j*weight)
    /* init */,stress(MatrixDim::Zero())
    /* init */,pkForce(VectorDim::Zero())
    /* init */,stackingFaultForce(VectorDim::Zero())
    /* init */,lineTensionForce(VectorDim::Zero())
    /* init */,velocity(VectorDim::Zero())
    /* init */,elasticEnergyPerLength(0.0)
    /* init */,coreEnergyPerLength(0.0)
    /* init */,inclusionID(-1)
    /* init */,slipVectors(std::make_pair(VectorDim::Zero(),VectorDim::Zero()))
    /* init */,cCD(Eigen::Matrix<double,1,ClusterDynamicsParameters<dim>::mSize>::Zero())
    /* init */,cDD(Eigen::Matrix<double,1,ClusterDynamicsParameters<dim>::mSize>::Zero())
    /* init */,selfClimbV(Eigen::Matrix<double,dim,ClusterDynamicsParameters<dim>::mSize>::Zero())
    /* init */,concentrationV(VectorDim::Zero())
    /* init */,concentrationVFit(VectorDim::Zero())
    {
        
    }

    template<int dim>
    DislocationQuadraturePoint<dim>::DislocationQuadraturePoint() :
    /* init */ sourceID(0)
    /* init */,sinkID(0)
    /* init */,qID(0)
    /* init */,abscissa(0.0)
    /* init */,weight(0.0)
    /* init */,SF(Eigen::Matrix<double,1,Ncoeff>::Zero())
    /* init */,r(VectorDim::Zero())
    /* init */,ru(VectorDim::Zero())
    /* init */,j(0.0)
    /* init */,rl(VectorDim::Zero())
    /* init */,dL(0.0)
    /* init */,stress(MatrixDim::Zero())
    /* init */,pkForce(VectorDim::Zero())
    /* init */,stackingFaultForce(VectorDim::Zero())
    /* init */,lineTensionForce(VectorDim::Zero())
    /* init */,velocity(VectorDim::Zero())
    /* init */,elasticEnergyPerLength(0.0)
    /* init */,coreEnergyPerLength(0.0)
    /* init */,inclusionID(-1)
    /* init */,slipVectors(std::make_pair(VectorDim::Zero(),VectorDim::Zero()))
    /* init */,cCD(Eigen::Matrix<double,1,ClusterDynamicsParameters<dim>::mSize>::Zero())
    /* init */,cDD(Eigen::Matrix<double,1,ClusterDynamicsParameters<dim>::mSize>::Zero())
    /* init */,selfClimbV(Eigen::Matrix<double,dim,ClusterDynamicsParameters<dim>::mSize>::Zero())
    /* init */,concentrationV(VectorDim::Zero())
    /* init */,concentrationVFit(VectorDim::Zero())
    {
        
    }

    template<int dim>
    typename DislocationQuadraturePoint<dim>::MatrixDimNdof DislocationQuadraturePoint<dim>::SFgaussEx() const
    { /*! The MatrixDimNdof matrix of shape functions at the k-th quadrature point
       */
        MatrixDimNdof temp(MatrixDimNdof::Zero());
        for (size_t n=0;n<Ncoeff;++n)
        {
            temp.template block<dim,dim>(0,n*dim)=MatrixDim::Identity()*SF(n);
        }
        return temp;
    }

    template<int dim>
    typename DislocationQuadraturePoint<dim>::VectorDim  DislocationQuadraturePoint<dim>::getGlideVelocity(const LinkType& parentSegment,
                                                                                                           const VectorDim& , // position x
                                                                                                           const VectorDim& fPK,
                                                                                                           const MatrixDim& S,
                                                                                                           const VectorDim& rl,
                                                                                                           const double& dL,
                                                                                                           const int& inclusionID
                                                                                                           )
    {
        // std::cout<<"parentSegment "<<parentSegment.tag()<<" has slipSystem Compare to nullPtr"<<(parentSegment.slipSystem()==nullptr)<<std::endl;
        
        if(parentSegment.slipSystem())
        {
            VectorDim n(parentSegment.glidePlaneNormal()); // plane normal
            VectorDim b(parentSegment.burgers()); // Burgers vector
            VectorDim t(rl);            // tangent vector
            
            // Select right-handed normal whenever possible
            if(parentSegment.loopLinks().size()==1)
            {// pick right-handed normal for n
                const typename LinkType::LoopLinkType& loopLink(**parentSegment.loopLinks().begin());
                if(std::fabs(loopLink.loop->slippedArea())>FLT_EPSILON)
                {
                    if(parentSegment.source->sID!=loopLink.source->sID)
                    {// NetworkLink and LoopLink are oriented in opposite direction
                        b*=-1.0;
                        t*=-1.0;
                    }
                }
            }
            
            VectorDim glideForce = fPK-fPK.dot(n)*n;
            double glideForceNorm(glideForce.norm());
            //        std::cout<<"fPK="<<fPK.transpose()<<std::endl;
            //        std::cout<<"glideForceNorm="<<glideForceNorm<<std::endl;
            
            if(glideForceNorm<FLT_EPSILON && parentSegment.network().stochasticForceGenerator)
            {
                glideForce=parentSegment.chord().cross(n);
                glideForceNorm=glideForce.norm();
                if(glideForceNorm>FLT_EPSILON)
                {
                    glideForce/=glideForceNorm;
                }
            }
            
            VectorDim vv=VectorDim::Zero();
            if(glideForceNorm>FLT_EPSILON)
            {
                //            std::cout<<"a"<<std::endl;
                
                //                    double v =parentSegment.network().poly.mobility->velocity(S,b,t,n,
                double v =parentSegment.slipSystem()->mobility->velocity(S,b,t,n,
                                                                         parentSegment.network().ddBase.poly.T,
                                                                         dL,parentSegment.network().ddBase.simulationParameters.dt,parentSegment.network().stochasticForceGenerator);
                // std::cout<<"v is "<<v<<std::endl;
                if(v<0.0 && v>=-FLT_EPSILON && !parentSegment.network().stochasticForceGenerator)
                {
                    v=0.0; // kill roundoff errors for small negative velocities
                }
                
                if(inclusionID>=0 && parentSegment.network().inclusions())
                {
                    v*=parentSegment.network().inclusions()->eshelbyInclusions().at(inclusionID)->mobilityReduction;
                }
                
                assert((parentSegment.network().stochasticForceGenerator || v>= 0.0) && "Velocity must be a positive scalar");
                const bool useNonLinearVelocity=true;
                if(useNonLinearVelocity && v>FLT_EPSILON && !parentSegment.network().stochasticForceGenerator)
                {
                    v= 1.0-std::exp(-v);
                }
                
                vv= v * glideForce/glideForceNorm;
            }
            return vv;
            
        }
        else
        {
            return VectorDim::Zero();
        }
        
    }

    template<int dim>
    void DislocationQuadraturePoint<dim>::updateForcesAndVelocities(const LinkType& parentSegment,const bool& isClimbStep)
    {
        
        const bool useSplineTangents(false);
        if(parentSegment.loopLinks().size()==1 && useSplineTangents)
        {
            const auto ll(*parentSegment.loopLinks().begin());
            const VectorDim prevNodePos(ll->prev->twin()? ll->prev->twin()->source->periodicPrev()->get_P()
                                        -ll->source->periodicPlanePatch()->shift
                                        +ll->prev->twin()->source->periodicPrev()->periodicPlanePatch()->shift
                                        : ll->source->periodicPrev()->get_P());
            const VectorDim nextNodePos(ll->next->twin()? ll->next->twin()->  sink->periodicNext()->get_P()
                                        -ll->  sink->periodicPlanePatch()->shift
                                        +ll->next->twin()->  sink->periodicNext()->periodicPlanePatch()->shift
                                        : ll->  sink->periodicNext()->get_P());
            
            
            const VectorDim node0(ll->source->networkNode==parentSegment.source? prevNodePos : nextNodePos);
            const VectorDim node1(ll->source->networkNode==parentSegment.source? ll->source->get_P() : ll->sink->get_P());
            const VectorDim node2(ll->source->networkNode==parentSegment.source? ll->sink->get_P() : ll->source->get_P());
            const VectorDim node3(ll->source->networkNode==parentSegment.source? nextNodePos : prevNodePos);
            
            CatmullRomSplineSegment<dim> cmSeg(node0,node1,node2,node3);
            //            const double paramU(QuadratureDynamicType::abscissa(parentSegment.quadraturePoints().size(),qID));
            const VectorDim llunitTangent(cmSeg.get_rl(abscissa));
            
            pkForce=(stress*parentSegment.burgers()).cross(llunitTangent);
            const MatrixDim totalStress(stress+forceToStress(stackingFaultForce+lineTensionForce,llunitTangent,parentSegment));
            const VectorDim totalForce(pkForce+stackingFaultForce+lineTensionForce);
            velocity=getGlideVelocity(parentSegment,r,totalForce,totalStress,llunitTangent,dL,inclusionID);
        }
        else
        {
            pkForce=(stress*parentSegment.burgers()).cross(rl);
            velocity=(isClimbStep? VectorDim::Zero() : getGlideVelocity(parentSegment,r,pkForce+stackingFaultForce+lineTensionForce,stress+forceToStress(stackingFaultForce+lineTensionForce,rl,parentSegment),rl,dL,inclusionID));
        }
        if(isClimbStep && parentSegment.network().climbSolver)
        {
            //            cCD=eval(parentSegment.network().climbSolver->CD->mobileClusters)(r,parentSegment.source->includingSimplex());
            cCD.setZero();
            for(const auto& microstructure : parentSegment.network().microstructures)
            {
                if(microstructure.get()!=static_cast<const MicrostructureBase<dim>* const>(&parentSegment.network()))
                {// not the DislocationDynamics physics
                    cCD += microstructure->mobileConcentration(r,nullptr,nullptr,parentSegment.source->includingSimplex());
                }
            }
            cDD=parentSegment.network().climbSolver->CD->cdp.dislocationMobileConcentration(parentSegment.burgers(),rl,pkForce,stress);
        }
    }

    template<int dim>
    void DislocationQuadraturePoint<dim>::setselfClimbV(const VectorDim selfClimbVDim, const size_t vacancyIndex, const VectorDim concentration)
    {
        selfClimbV.col(vacancyIndex)=selfClimbVDim;
        velocity = selfClimbVDim;
        concentrationVFit = concentration; //vector, value--fit concentration, direction--bxt
    }

    template<int dim>
    typename DislocationQuadraturePoint<dim>::MatrixDim DislocationQuadraturePoint<dim>::forceToStress(const VectorDim& force,const VectorDim& unitTangent,const LinkType& parentSegment) const
    {
        // std::cout<<" Curvature norm "<<cmSeg.get_rll(paramU).norm()<<std::endl;
        const double burgersNorm(parentSegment.burgers().norm());
        if(burgersNorm>FLT_EPSILON)
        {
            const double resolvedtensionStress (force.norm()/burgersNorm);
            const VectorDim unitBurgers(parentSegment.burgers()/burgersNorm);
            const MatrixDim tensionStress(resolvedtensionStress*(unitBurgers*parentSegment.glidePlaneNormal().transpose() + parentSegment.glidePlaneNormal()*unitBurgers.transpose()));
            const VectorDim eqPKForce ((tensionStress*parentSegment.burgers()).cross(unitTangent));
            const double eqForceNorm(eqPKForce.norm());
            if (eqForceNorm>FLT_EPSILON)
            {
                if (eqPKForce.dot(force) > 0.0)
                {
                    return tensionStress;
                }
                else
                {
                    return -tensionStress;
                }
            }
        }
        return MatrixDim::Zero();
    }

    template struct DislocationQuadraturePoint<3>;

    template<int dim>
    typename DislocationQuadraturePointContainer<dim>::VectorNdof DislocationQuadraturePointContainer<dim>::nodalVelocityLinearKernel(const int& k) const
    { /*!@param[in] k the current quadrature point
       *\returns The kernel N^T(k)*v(k)*j(k)
       */
        return quadraturePoint(k).SFgaussEx().transpose()*quadraturePoint(k).velocity*quadraturePoint(k).j;
    }

    template<int dim>
    typename DislocationQuadraturePointContainer<dim>::MatrixNdof DislocationQuadraturePointContainer<dim>::nodalVelocityBilinearKernel(const int& k) const
    { /*! @param[in] k the current quadrature point
       *  The stiffness matrix integrand evaluated at the k-th quadrature point.
       *	\f[
       *		\mathbf{K}^* = \mathbf{N}^T \mathbf{B} \mathbf{N} \frac{dl}{du}
       *	\f]
       */
        const MatrixDimNdof SFEx(quadraturePoint(k).SFgaussEx());
        return SFEx.transpose()*SFEx*quadraturePoint(k).j;
    }

    template<int dim>
    typename DislocationQuadraturePointContainer<dim>::VectorDim DislocationQuadraturePointContainer<dim>::pkKernel(const int& k) const
    { /*!@param[in] k the current quadrature point
       *\returns dF_PK/du=dF_PK/dL*dL/du at quadrature point k, where
       * u in [0,1] is the spline parametrization
       */
        return quadraturePoint(k).pkForce*quadraturePoint(k).j;
    }

    template<int dim>
    typename DislocationQuadraturePointContainer<dim>::MatrixDim DislocationQuadraturePointContainer<dim>::stressKernel(const int& k) const
    { /*!@param[in] k the current quadrature point
       *\returns d_sigma/du=d_sigma/dL*dL/du at quadrature point k, where
       * u in [0,1] is the spline parametrization
       */
        return quadraturePoint(k).stress*quadraturePoint(k).j;
    }

    template<int dim>
    typename DislocationQuadraturePointContainer<dim>::VectorDim DislocationQuadraturePointContainer<dim>::glideVelocityKernel(const int& k) const
    {
        return quadraturePoint(k).velocity*this->quadraturePoint(k).j;
    }

    template<int dim>
    void DislocationQuadraturePointContainer<dim>::updateKernel(const LinkType& parentSegment,
                                                                const StraightDislocationSegment<dim>& ss,
                                                                const double& L0,
                                                                const VectorDim& c)
    {
        for(const auto& shift : parentSegment.network().ddBase.periodicShifts)
        {
            //            std::cout<<"shift="<<shift.transpose()<<std::endl;
            
            SegmentSegmentDistance<dim> ssd(ss.P0,ss.P1,parentSegment.source->get_P()+shift,parentSegment.sink->get_P()+shift);
            //                        const double dr(ssd.dMin/(L0+ss.length));
            const double dr(ssd.dMin/(L0));
            
            if(dr<10.0)
            {// full interaction
                for (auto& qPoint : quadraturePoints())
                {
                    //                    std::cout<<"qPoint="<<qPoint.qID<<", r="<<qPoint.r.transpose()<<std::endl;
                    qPoint.stress += ss.stress(qPoint.r+shift);
                }
            }
            else if(dr<100.0)
            {// 2pt interpolation
                const MatrixDim stressSource(ss.stress(parentSegment.source->get_P()+shift));
                const MatrixDim stressSink(ss.stress(parentSegment.sink->get_P()+shift));
                for (auto& qPoint : quadraturePoints())
                {
                    qPoint.stress += (1.0-qPoint.abscissa)*stressSource+qPoint.abscissa*stressSink;
                }
            }
            else
            {// 1pt interpolation
                const MatrixDim stressC(ss.stress(c+shift));
                for (auto& qPoint : quadraturePoints())
                {
                    qPoint.stress += stressC;
                }
            }
            
            if(parentSegment.network().computeElasticEnergyPerLength)
            {
                for (auto& qPoint : quadraturePoints())
                {
                    qPoint.elasticEnergyPerLength += ss.elasticInteractionEnergy(qPoint.r+shift,qPoint.rl,parentSegment.burgers());
                }
            }
            
        }
    }

    template<int dim>
    void DislocationQuadraturePointContainer<dim>::update(const LinkType& parentSegment,const bool& isClimbStep)
    {
        //        std::cout<<parentSegment.tag()<<" updating"<<std::endl;
        
        const bool useLoopBasedKernels(false);
        
        if(this->size())
        {
            if(parentSegment.network().computeDDinteractions)
            {
                const double L0(parentSegment.chord().norm());
                const VectorDim c(0.5*(parentSegment.source->get_P()+parentSegment.sink->get_P()));
                if(useLoopBasedKernels)
                {
                    for(const auto& loop : parentSegment.network().loops())
                    {
                        for(const auto& patch : loop.second.lock()->patches().globalPatches())
                        {
                            for(size_t k0=0;k0<patch.second.size();++k0)
                            {
                                const size_t k1(k0+1<patch.second.size()? k0+1 : 0);
                                const VectorDim& P0(patch.second[k0]);
                                const VectorDim& P1(patch.second[k1]);
                                const VectorDim chord(P1-P0);
                                const double chordLength(chord.norm());
                                if(chordLength>FLT_EPSILON)
                                {
                                    const VectorDim tangent(chord/chordLength);
                                    //                                const StraightDislocationSegment<dim> ss(parentSegment.network().poly,P0-patch.first->shift,P1-patch.first->shift,loop.second.lock()->burgers(),chordLength,tangent);
                                    const StraightDislocationSegment<dim> ss(parentSegment.network().ddBase.poly,P0,P1,loop.second.lock()->burgers(),chordLength,tangent,parentSegment.network().ddBase.EwaldLength);
                                    updateKernel(parentSegment,ss,L0,c);
                                }
                            }
                        }
                    }
                }
                else
                {
                    for(const auto& link : parentSegment.network().networkLinks())
                    {
                        if(!link.second.lock()->hasZeroBurgers())
                        {
                            const StraightDislocationSegment<dim>& ss(link.second.lock()->straight);
                            updateKernel(parentSegment,ss,L0,c);
                        }
                    }
                }
            }
            
            // Stacking fault contribution in the matrix
            if(parentSegment.slipSystem() && parentSegment.glidePlanes().size()==1)
            {
                const auto& glidePlane(**parentSegment.glidePlanes().begin());
                const auto& slipSystem(*parentSegment.slipSystem());
                
                
                // Add stacking fault force
                const double eps=1.0e-2;
                VectorDim outDir(parentSegment.unitDirection().cross(slipSystem.unitNormal));
                const double outDirNorm(outDir.norm());
                if(outDirNorm>FLT_EPSILON)
                {
                    outDir/=outDirNorm;
                    std::vector<std::pair<VectorDim,VectorDim>> qPointSlip(quadraturePoints().size(),std::make_pair(VectorDim::Zero(),VectorDim::Zero())); // accumulated slip vectors (outside,inside) for each qPoint
                    
                    for(const auto& weakSourceLoop : parentSegment.network().loops())
                    {
                        const auto sourceLoop(weakSourceLoop.second.lock());
                        if(sourceLoop->slipSystem())
                        {
                            if(slipSystem.n.base()==sourceLoop->slipSystem()->n.base()) // "opposite" slip systems have same normal and opposite slip directions, so this is ok
                            {// same glide plane family
                                
                                for(auto& qPoint : quadraturePoints())
                                {
                                    if(qPoint.inclusionID>=0 || sourceLoop->slipSystem()->isPartial())
                                    {// point inside inclusion, or contribution of a partial slip system
                                        qPoint.slipVectors.first -=sourceLoop->patches().windingNumber(qPoint.r + eps*outDir)*sourceLoop->burgers(); // slip vector is negative the burgers vector. windingNumber will skip parallel planes
                                        qPoint.slipVectors.second-=sourceLoop->patches().windingNumber(qPoint.r - eps*outDir)*sourceLoop->burgers(); // slip vector is negative the burgers vector. windingNumber will skip parallel planes
                                    }
                                }
                            }
                        }
                    }
                    
                    for(auto& qPoint : quadraturePoints())
                    {
                        if((qPoint.slipVectors.first-qPoint.slipVectors.second).squaredNorm()>FLT_EPSILON)
                        {
                            //                                auto& qPoint(loopLink->networkLink()->quadraturePoints()[q]);
                            if(qPoint.inclusionID<0)
                            {// qPoint is not inside an inclusion, we use the matrix gamma-surface
                                
                                const double gamma1(slipSystem.n.misfitEnergy(qPoint.slipVectors.first));  // outer point
                                const double gamma2(slipSystem.n.misfitEnergy(qPoint.slipVectors.second)); // inner point
                                
                                double gammaNoise(0.0);
                                if(slipSystem.planeNoise)
                                {
                                    gammaNoise=std::get<2>(slipSystem.gridInterp(qPoint.r-glidePlane.P));
                                }
                                qPoint.stackingFaultForce+= -(gamma2-gamma1+gammaNoise)*outDir;
                            }
                            else
                            {// qPoint is inside an inclusion, we use the inclusion gamma-surface
                                
                                const auto& secondPhase(parentSegment.network().inclusions()->eshelbyInclusions().at(qPoint.inclusionID)->secondPhase);
                                if(secondPhase)
                                {
                                    const double gamma1(secondPhase->misfitEnergy(qPoint.slipVectors.first ,&slipSystem.n));  // outer point
                                    const double gamma2(secondPhase->misfitEnergy(qPoint.slipVectors.second,&slipSystem.n)); // inner point
                                    qPoint.stackingFaultForce+= -(gamma2-gamma1)*outDir;
                                }
                            }
                        }
                    }
                }
                
                // Add solid-soution noise
                if(slipSystem.planeNoise)
                {
                    for (auto& qPoint : quadraturePoints())
                    {
                        const auto noiseVal(slipSystem.gridInterp(qPoint.r-glidePlane.P));
                        qPoint.stress += std::get<0>(noiseVal);
                    }
                }
            }
            
            for (auto& qPoint : quadraturePoints())
            {
                
                //Add line tension contribution
                if (parentSegment.network().alphaLineTension>0.0 && !parentSegment.hasZeroBurgers() && parentSegment.chordLength()>FLT_EPSILON)
                {
                    //Add the line tension contribution due to only non -zero segments
                    //                    for (const auto &ll : parentSegment.loopLinks())
                    //                    {
                    //                        const double paramU (ll->source->networkNode==parentSegment.source ? qPoint.abscissa : 1.0-qPoint.abscissa);
                    //                        const auto spline(ll->spline());
                    //                        const VectorDim llunitTangent(spline.get_rl(paramU));
                    //                        const double qPointEnergyDensity (parentSegment.network().alphaLineTension * parentSegment.network().ddBase.poly.C2 * (ll->loop->burgers().squaredNorm()-parentSegment.network().ddBase.poly.nu*(std::pow(llunitTangent.dot(ll->loop->burgers()),2))));
                    //                        qPoint.coreEnergyPerLength+=qPointEnergyDensity;
                    //
                    //                        const VectorDim rll(spline.get_rll(paramU));
                    //                        if(!std::isnan(rll.squaredNorm()))
                    //                        {// curvature can be nan for straight lines
                    //                            const VectorDim qPointForceVector (qPointEnergyDensity * rll);
                    //                            qPoint.lineTensionForce+=qPointForceVector;
                    //                        }
                    //                    }
                    
                    // Collect burgers,tangent,curvature for each loopLink
                    std::vector<std::tuple<VectorDim,VectorDim,VectorDim>> linkSplineVector; // burgers,tangent,curvature
                    for (const auto &ll : parentSegment.loopLinks())
                    {
                        const double paramU (ll->source->networkNode==parentSegment.source ? qPoint.abscissa : 1.0-qPoint.abscissa);
                        const auto spline(ll->spline());
                        linkSplineVector.emplace_back(ll->loop->burgers(),spline.get_rl(paramU),spline.get_rll(paramU));
                    }
                    
                    // Compute core energy
                    for(size_t ii=0;ii<linkSplineVector.size();++ii)
                    {
                        for(size_t jj=ii;jj<linkSplineVector.size();++jj)
                        {
                            const double preFactor(ii==jj? parentSegment.network().alphaLineTension * parentSegment.network().ddBase.poly.C2 : 2.0*parentSegment.network().alphaLineTension * parentSegment.network().ddBase.poly.C2);
                            const auto& bii(std::get<0>(linkSplineVector[ii]));
                            const auto& bjj(std::get<0>(linkSplineVector[jj]));
                            const auto& tii(std::get<1>(linkSplineVector[ii]));
                            const auto& tjj(std::get<1>(linkSplineVector[jj]));
                            qPoint.coreEnergyPerLength+=preFactor*(bii.dot(bjj)*tii.dot(tjj)-parentSegment.network().ddBase.poly.nu*bii.dot(tii)*bjj.dot(tii));
                        }
                    }
                    
                    // Compute line tension force
                    for(size_t ii=0;ii<linkSplineVector.size();++ii)
                    {
                        const auto& kii(std::get<2>(linkSplineVector[ii]));
                        if(!std::isnan(kii.squaredNorm()))
                        {
                            qPoint.lineTensionForce+=qPoint.coreEnergyPerLength*kii;
                        }
                    }
                }
                
                // Add other stress contributions, and compute PK force
                for(const auto& microstructure : parentSegment.network().microstructures)
                {
                    if(microstructure.get()!=static_cast<const MicrostructureBase<dim>* const>(&parentSegment.network()))
                    {// not the DD physics, which we already accounted for above
                        qPoint.stress += microstructure->stress(qPoint.r,nullptr,nullptr,parentSegment.source->includingSimplex());
                    }
                }
                
                qPoint.updateForcesAndVelocities(parentSegment,isClimbStep);
            }

            // Calculate the core concentration along the dislocation line
            for(auto& qPoint : quadraturePoints())
            {   
                const double stressTrace(qPoint.stress.trace());
                // find dOmegaV of vacacny from CD
                double dOmegav = 0.0;
                auto vposition = std::find_if(parentSegment.network().climbSolver->CD->cdp.msVector.begin(), parentSegment.network().climbSolver->CD->cdp.msVector.end(), [](int x) { return x == -1; });
                
                if (vposition != parentSegment.network().climbSolver->CD->cdp.msVector.end()) 
                {
                    size_t vindex = std::distance(parentSegment.network().climbSolver->CD->cdp.msVector.begin(), vposition);
                    dOmegav = parentSegment.network().climbSolver->CD->cdp.msRelRelaxVol[vindex];
                    // std::cout<<"vindex = "<<vindex<<", dOmegav for vacancy ="<< dOmegav << std::endl;
                } 
                else 
                {
                    std::cout <<magentaColor << "warning: No -1 found in msVector." << std::endl;
                    assert(0 && "warning: No -1 found in msVector when calculating the core concentration of vacancy");
                }

                const double Ufc(parentSegment.network().climbSolver->CD->cdp.Ufc);
                const double Omega(parentSegment.network().ddBase.poly.Omega);
                const VectorDim pkF(qPoint.pkForce+qPoint.stackingFaultForce); //added by aiya 2025-12-15
                // const VectorDim pkF(qPoint.pkForce);
                const VectorDim b(parentSegment.burgers());
                const VectorDim t(qPoint.rl);
                const VectorDim bxt(b.cross(t));
                // const double c0(exp(-(Ufc + stressTrace*dOmegav*Omega/3.0)/parentSegment.network().ddBase.poly.kB/parentSegment.network().ddBase.poly.T));
                const double c0(exp(-(Ufc)/parentSegment.network().ddBase.poly.kB/parentSegment.network().ddBase.poly.T));
                const double temp(Omega*pkF.dot(bxt)/parentSegment.network().ddBase.poly.kB/parentSegment.network().ddBase.poly.T/bxt.norm()/bxt.norm());
                const double cd(( c0*std::exp(temp) ) / ( 1 + c0*std::exp(temp) ));
                // const double cd( c0*std::exp(temp) );
                
                qPoint.concentrationV = cd*bxt.normalized();
            }
            
        }
    }

    template<int dim>
    void DislocationQuadraturePointContainer<dim>::create(const LinkType& parentSegment,
                                                          const double& quadPerLength,
                                                          const bool& isClimbStep)
    {
        
        this->clear();
        
        if(    !parentSegment.hasZeroBurgers()
           &&  !parentSegment.isBoundarySegment()
           &&  ((parentSegment.isGlissile() && !isClimbStep) || (parentSegment.isSessile() && isClimbStep) || parentSegment.network().computeElasticEnergyPerLength)
           )
        {
            const int order=QuadPowDynamicType::lowerOrder(quadPerLength*parentSegment.chord().norm());
            const MatrixNcoeff  SFCH(parentSegment.sfCoeffs());
            const MatrixNcoeffDim qH(parentSegment.hermiteDofs());
            for(int q=0;q<order;++q)
            {
                this->emplace_back(parentSegment,q,order,SFCH,qH);
            }
        }
    }

    template<int dim>
    const typename DislocationQuadraturePointContainer<dim>::DislocationQuadraturePointContainerType& DislocationQuadraturePointContainer<dim>::quadraturePoints() const
    {
        return *this;
    }

    template<int dim>
    typename DislocationQuadraturePointContainer<dim>::DislocationQuadraturePointContainerType& DislocationQuadraturePointContainer<dim>::quadraturePoints()
    {
        return *this;
    }

    template<int dim>
    const typename DislocationQuadraturePointContainer<dim>::DislocationQuadraturePointType& DislocationQuadraturePointContainer<dim>::quadraturePoint(const int& k) const
    {
        return this->operator[](k);
    }

    template<int dim>
    typename DislocationQuadraturePointContainer<dim>::VectorNdof DislocationQuadraturePointContainer<dim>::nodalVelocityVector(const LinkType& parentSegment) const
    { /*\returns The segment-integrated nodal velocity vector int N^T*v dL
       */
        VectorNdof Fq(VectorNdof::Zero());
        if(parentSegment.chordLength()>FLT_EPSILON)
        {
            QuadratureDynamicType::integrate(this->size(),this,Fq,&DislocationQuadraturePointContainerType::nodalVelocityLinearKernel);
        }
        return Fq;
    }

    template<int dim>
    typename DislocationQuadraturePointContainer<dim>::MatrixNdof DislocationQuadraturePointContainer<dim>::nodalVelocityMatrix(const LinkType& parentSegment) const
    {
        //        MatrixNdof Kqq(MatrixNdof::Zero());
        //        if(corder==0)
        //        {// Analytical integral can be performed
        //            const double L(parentSegment.chordLength());
        //            Kqq<<L/3.0,  0.0,  0.0, L/6.0,  0.0,  0.0,
        //            /**/   0.0,L/3.0,  0.0,   0.0,L/6.0,  0.0,
        //            /**/   0.0,  0.0,L/3.0,   0.0,  0.0,L/6.0,
        //            /**/ L/6.0,  0.0,  0.0, L/3.0,  0.0,  0.0,
        //            /**/   0.0,L/6.0,  0.0,   0.0,L/3.0,  0.0,
        //            /**/   0.0,  0.0,L/6.0,   0.0,  0.0,L/3.0;
        //        }
        //        else
        //        {// Numerical integral must be performed
        //            assert(0 && "WE NEED TO INCREASE qOrder FOR THE FOLLOWING INTEGRATION, SINCE EVEN FOR LINEAR SEGMENTS Kqq IS NOT INTEGRATED CORRECLTY FOR SMALL qOrder");
        //            assert(0 && "THIS MUST RETURN A NON_ZERO VALUE EVEN FOR SEGMENTS WHICH DONT HAAVE QUADRATURE POINTS TO CORRECTLY SOVE K*V=F");
        //            QuadratureDynamicType::integrate(this->size(),this,Kqq,&DislocationQuadraturePointContainerType::nodalVelocityBilinearKernel);
        //        }
        //        return Kqq;
        
        const double L(parentSegment.chordLength());
        return (MatrixNdof()<<L/3.0,  0.0,  0.0, L/6.0,  0.0,  0.0,
                /*         */   0.0,L/3.0,  0.0,   0.0,L/6.0,  0.0,
                /*         */   0.0,  0.0,L/3.0,   0.0,  0.0,L/6.0,
                /*         */ L/6.0,  0.0,  0.0, L/3.0,  0.0,  0.0,
                /*         */   0.0,L/6.0,  0.0,   0.0,L/3.0,  0.0,
                /*         */   0.0,  0.0,L/6.0,   0.0,  0.0,L/3.0).finished();
    }

    template<int dim>
    typename DislocationQuadraturePointContainer<dim>::VectorDim DislocationQuadraturePointContainer<dim>::glideVelocityIntegral() const
    {/*!\returns The integral of the glide velocity over the segment.
      */
        VectorDim V(VectorDim::Zero());
        QuadratureDynamicType::integrate(this->quadraturePoints().size(),this,V,&DislocationQuadraturePointContainerType::glideVelocityKernel);
        return V;
    }

    template<int dim>
    typename DislocationQuadraturePointContainer<dim>::VectorDim DislocationQuadraturePointContainer<dim>::pkIntegral() const
    {/*!\returns The integral of the PK force over the segment.
      */
        VectorDim F(VectorDim::Zero());
        QuadratureDynamicType::integrate(this->quadraturePoints().size(),this,F,&DislocationQuadraturePointContainerType::pkKernel);
        return F;
    }

    template<int dim>
    typename DislocationQuadraturePointContainer<dim>::MatrixDim DislocationQuadraturePointContainer<dim>::stressIntegral() const
    {/*!\returns The integral of the stress over the segment.
      */
        MatrixDim stressInt(MatrixDim::Zero());
        QuadratureDynamicType::integrate(this->quadraturePoints().size(),this,stressInt,&DislocationQuadraturePointContainerType::stressKernel);
        return stressInt;
    }

    template class DislocationQuadraturePointContainer<3>;

}
#endif
