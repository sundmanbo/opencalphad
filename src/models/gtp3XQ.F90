!
! gtp3XQ for for MQMQA
!
!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!
!>     15B. Section: calculate G and other things for MQMQA and Toop/Kohler
!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!
!
! Remaining things to do:
! *. fix the lost control of ternary asymmetries
! *. When TDB file generates ternaries make sure ternary quads are species
! *. Make sure TDB file can set ternary symmetries
! *. Check expression for the asymmetrik ivk_ij etc ... savenu, savegamma!!!
! 1. Write the code for the ternary_factor for ternary parameters
! 2. Test calculations of several systems and compare with FS
!
! I have added a new routine to set a single asymmetric ternary secifying
! one corner as the Toop quad and generate the vk_ij for the two binary sides.
! I believe the previous routine was wrong because it added asymmetry
! to all binaries attached to a Toop quad.  But I have not finished this.
!
!-----------------------------------------------------
! I lost control of these subroutines, a list with some info:
! config_entropy_mqmqa written 2020, no recent changes
! calc_mqmqa           2026 excess
! new_mqmqa_excess     new excess
! dvkij_dzijk          partial derivatives of binary excess with Claude fix
! mqmqa_excesspar_name writes a excess parameter name with all constituents
! mqmqa_add_tersys_link called from gtp3B entering MQMQA excess parameter
! ternary_factor1      calculates composition dependence of ternary parameter 
! convert_y2quadx      relation between OC y fractions to quad fractions ??
! set_quadfractions    copy OC yfr (CEQ) to quad fractions
! init_excess_asym     calculates composition variable values incl asymmetries
!                      or maybe setup the logics to calculate them?
! pairfracs            updates values of y_i/k and \xi_ij ??
! ibin function        find binaries associated with a ternary
! ijklx function       finds quad index of quadfraction i,j,k,l
! new_ternary_asym     new code to set asymmeric constituents of single ternary
! loop_all_ternaries   used by new_ternary_asym for each varkappa
! addcat               used by new_ternary
! addquad              check if quad already included
! calcasymvar          calculates vk_ij, w_ij and y_i/k (and derivatives?)
!                      and allocates ivk_ij etc from quads
! init_symmetric_varkappa
! varkappa1            set values of vk_ij, xi_ij and y_k from quadfractions
! set_ternary_asymmetry_tdb sets a ternary asymmetry from a TDB file
! set_tdbasymmetries  
! skip_2_name          untility to set asymmetries
! correlate_const_and_quads called from gtp3B when reading a TDB
! list_quads           handle listing from pmon6 (user i/f)
! list_quads_with_single_cation handle listing from pmon6 (user i/f)
! listconst            list constituents
! listpartree          list the parameters of an mqmqa phase
! quadprops            called from pmon6
! list_ternary_cations listing of vk_ij, xi_ij and y_k expressions
! list_mqmqa_variables list MQMQA variables expressions and values
! list_tersys          lists ternary systems
! list_mqmqa_asym2     lists quads, groups and ternaries with letters
! mqmqa_asymsets2      asymmetric constituents of a binary, several anions
! list_mqmqa_var2      lists quad, pair and binary fractions, several anions
! mqmqa_quad_of_species  constituent index of a quad species
! list_quads_as_species  LIST QUADS AS_SPECIES or SHORT, w_ABxy and quad name
! list_mqmqa_quad_details  quads with stoichiometry and bonds
! list_compvar         lists composition variables
! quad2cat             extract cation indices (one or two) from a quad
! -------------------- no more
!
! AI Calude note:
! 2026-08-31 dead-code cleanup: removed calc_ternarymq, calc_newdvkij_values,
! add_ternary_asym, idonotunderstand, varkappa7, extract_asym, convert_asymm,
! setasym, order3KKK, list_quads_short, toop_ternary -- all had zero call
! sites anywhere in the tree (checked incl. comments/doc markers, and the
! order3KKK/setasym pair which only called each other). Full pre-cleanup
! copy kept at Claude2/gtp3XQ.F90.before-cleanup.
! 2026-10-10 second cleanup: removed binsym, terind, test_asymm (no callers)
! and order3 (only called by terind); two unreachable blocks (old ternary
! py3 code after goto 400 in new_mqmqa_excess, error exit in varkappa1);
! 294 unused local variables, 132 unused FORMAT statements and 22 unused
! statement labels. Tested identical on all.OCM and the MQMQA macros.
!

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine config_entropy_mqmqa
!\begin{verbatim}
 subroutine config_entropy_mqmqa1(phvar,moded,lokph,tval)
! dummy
   implicit none
   type(gtp_phase_varres), pointer :: phvar
   integer moded,lokph
   double precision tval
!\end{verbatim}
! modified arguments for call
   integer ncon
! fq is max number of quads
! fz max number of constituents on a sublattice
! f1s dimension for other arrays ceff1 etc
!   integer, parameter :: fq=99, fz=20, f1=50
! Problem with fq=20 ...
! Claude 2026.10.16: fq=99 (maxquads) as 13 cations give 91 quads, only the
! used part of the large arrays is set to zero below
   integer, parameter :: fq=99, fz=50, f1s=50
! max allower error in sum ceqf1=1 and ceqf2=1
   double precision, parameter :: ceqferr=1.0D-7
! number of pairs and sublattice fractions
   integer noofpair
! not needed ....
!   integer loksp,nspel,ielno(10),nextra,ncation
! these are used to as index of species on sublatte 1 (ee,ff) and 2 (gg,hh)
   integer ee,ff,gg,hh
! loop variables
   integer s1,s2,s3
! pointer? to mqmqaf record with all fraction records
! site fractions and amounts
!   double precision yy1(fz),yy2(fz),nn1(fz),nn2(fz)
   double precision yy1(fz),yy2(fz)
! fractions in sublattices
! contyp is initiated in gtp3B.F90 when reading the database
! contyp(1-4,i) specify sublattice +/- of element and if alone or mixing 2/1
! contyp(5,i) is is the pair index for a quadrupols that is a pair
! contyp(6-7,i) for a pair are species index
! contyp(8-9,i) for a pair are ZERO
! contyp(6-9,i) for other quadrupols are pair indices (2 or 4 indicies)
! contyp(10,i)  should be i ... just as a check
! contyp(11,i)  for a pair is constituent index in sublattice 1
! contyp(12,i)  for a pair is constituent index in sublattice 1
! contyp(11-12,i) for other quadrupoles are zero
   integer mpj
! %pinq(pair) is index in %contyp for a pair
! cridx(pair_index) is the index of corresponding quad %contyp(5,q) is pair
!   integer cridx(f1) REDUNDANT
! Index to the 2-4 sublattice fractions associated with a quad
!  integer fyqix(2,fq),fyqix2(2,fq)
! pair and coord.equiv fractions for pairs in a  quad
   double precision pair(fq),ceqf1(fq),ceqf2(fq)
! test correct way to calculate pair fraction
   double precision cpair(fq),dcpair(fq,fq),cpairsum,dcpairsum(fq),dp(fq,fq)
   double precision spair(fq)
! various factors
   double precision fffy,fff1,fff2
   double precision ffem,ffceq1,ffceq2,once1,once2
! indicate which species that are involved in a quadrupole
!   integer involved(noofsp),stoix1,stoix2
! species in sublatice 1 and 2
   integer nspin(2),eesub,ggsub
! first and second derivatives wrt constituents ...
!   double precision dma1 is coefficent of site fraction in subl 1 for quad 
!   double precision dms1 is sum of coefficents in subl 1 for a quad i
! sum each part separately
   double precision tsub,dvvv(fq,fq),lsub(fq),tend
   double precision ssub,dssub(fq),send,dsend(fq),squad,dsquad(fq)
! 2026-05-11 diag: dchain accumulates the would-be chain-rule contribution
!                  to dsquad without applying it, so we can see its size
   double precision dchain(fq)
! first index is sublattice constituent, second is quad index
   double precision b1iA(fz,fq),b2iX(fz,fq),b1iAB(fq),b2iXY(fq),sum1AB,sum2XY
! this should give stoichiometry of (species,quad) on the two sublattices
   double precision dmy1(fz,fq),dmy2(fz,fq)
! second derivatives d2xx of site fractions ...
   double precision d2yy1(fz,fq*(fq+1)/2),d2yy2(fz,fq*(fq+1)/2)
   double precision dpair(f1s,fq),yfrac,dummy1,dq1
   double precision dyy1(fz,fq),dyy2(fz,fq),dceqf1(f1s,fq),dceqf2(f1s,fq)
   double precision alone1,alone2
   character conname*24,spname1*24,spname2*24,connames(fq)*24
   double precision endkvot(fq)
   double precision mulceq(f1s)
! this is a scaling with total amount of atoms
   double precision invnorm,fqq,pairceq
! quad entropy rewritten ...
   integer pair1,pair2,pair3,pair4
! save here the indices of constituents in sublattices of pairs
! needed for the charge equivalent fractions, ceqf1 and ceqf2
! MAYBE NOT NEEDED when %contyp(11..12,quad) have constituent indices?
   integer eij(2,fq),nomix,all2,q1,s7,s8
! modfied AB/XY loop requires, pq is pair indices, subcon is sublattices indices
! pqq is pair index in %contyp ...
! fq is index in corresponding %constoi
   integer pq(4),pqq(4),sq1(2),sq2(2),fq1(2),fq2(2)
! test of indexing problem
   integer line757
! Claude 2026.10.15 exact second derivatives: each entropy term is
! y_q*c*ln(f(y)), cy1/cy2/cpr/cc1/cc2(k,q) collect the coefficient c of
! ln(yy1(k)), ln(yy2(k)), ln(pair(k)), ln(ceqf1(k)), ln(ceqf2(k)) for quad q
   double precision cy1(fz,fq),cy2(fz,fq),cpr(fq,fq),cc1(fz,fq),cc2(fz,fq)
   double precision h2q(fq,fq),uu(fq),ww(fq)
! to avoid adding quadrupols twice
   logical ddebug
!
! This is a maybe a reasonable place to initiate csumx for excess parameters?
!   if(allocated(mqmqa_data%csumx)) then
! this is used in calc_mqmqa to skip excess terms with very small fractions.
!      write(*,*)'3XQ Maybe initiating csumx to FALSE'
! initiating here leads to failed convergece, initiated now in calcg_internal
!      mqmqa_data%csumx=.FALSE.
!   endif
   ncon=phlista(lokph)%tnooffr
   ddebug=.FALSE.
! ensure ternary paifractions is updated
!   mqmqa_data%mqmqa_terasym1=mqmqa_data%mqmqa_terasym1+1
!   ddebug=.TRUE.
   if(ddebug) write(*,*)'3X in config_entropy_mqmqa1',lokph,moded,ncon
!   phrec=phlista(lokph)
   invnorm=phvar%abnorm(1)
!   invnorm=one
!   phvar%abnorm(1)=one
!   phvar%abnorm(1)=one
! We should probably update abnorm(2) and (3) also ...
!   phvar%abnorm(2)=invnorm*phvar%abnorm(2)
!   phvar%abnorm(3)=invnorm*phvar%abnorm(3)
!
!   write(*,'(a,i3,1pe12.3)')'3X in MQMQA, version 5: ',ncon,one/invnorm
!
   if(.not.allocated(mqmqa_data%contyp)) then
      write(*,*)'3X MQMQA missing constituent information'
      gx%bmperr=4399; goto 1000
   endif
   if(ncon.ne.mqmqa_data%nconst) then
      write(*,*)'3Xncon, %nconst: ',ncon,mqmqa_data%nconst
      stop '3X constituent problems in mqmqa ...'
   endif
!   write(*,*)'3X error return as unfinished'
!   gx%bmperr=4399; goto 1000
!   if(.not.allocated(phvar%mqmqaf%yy1)) then
! THIS MOVED BELOW BUT SHOULD EVENTUALLY BE HERE
! allocating fraction arrayes for use in entropy an excess calculations
!      write(*,*)'3X allocating phase_varres%mqmqaf arrays'
!      allocate(phvar%mqmqaf%yy1(20))
!      allocate(phvar%mqmqaf%yy2(20))
!... add more ...
!   endif
! to avoid typing too much (should mqmqaf be a target? no compiler error)
! problem allocating arrays to this pointer !!!
!   mqf=>phvar%mqmqaf
   do s1=1,ncon
! wow, using phase constituent order to find quad name !! Keep it at present
!      conname=splista(phrec%constitlist(mqmqa_data%contyp(10,s1)))%symbol
   conname=splista(phlista(lokph)%constitlist(mqmqa_data%contyp(10,s1)))%symbol
      connames(s1)=conname
      if(ddebug) write(*,3)s1,(mqmqa_data%contyp(s2,s1),s2=1,14),&
           (mqmqa_data%constoi(s2,s1),s2=1,4),phvar%yfr(s1),trim(conname)
3     format('3X mq:',i2,1x,4i2,1x,i3,1x,4i2,1x,i2,4i3,4F5.1,F5.2,1x,a)
   enddo
   if(ddebug) then
      do s1=1,ncon
         write(*,4)s1,(mqmqa_data%pp(s2,s1),s2=1,4),trim(connames(s1))
4        format('3X pp:',i2,4(F8.5),2x,a)
      enddo
   endif
!   write(*,'(a,20i3)')'3X pinq: ',(mqmqa_data%pinq(s1),s1=1,mqmqa_data%npair)
!   write(*,6)phvar%yfr
! maybe use mqf variables?  Need allocation
! local variables can be replaced by those stored in phvar
! local fraction variables and derivatives
   yy1=zero; yy2=zero; pair=zero; ceqf1=zero; ceqf2=zero;
   b1iA=zero; b2iX=zero; dpair=zero; dceqf1=zero; dceqf2=zero
   b1iAB=zero; b2iXY=zero; dmy1=zero; dmy2=zero
   cpair=zero; dcpair=zero
! write(*,431)'3X d2S/Rx:',((phvar%d2gval(ixsym(s2,s3),1),s3=s2,ncon),s2=1,ncon)
! any species used below is indicated by a 1 or 2 depending on sublattice
!   do s1=1,ncon
!      if(mqmqa_data%contyp(5,s1).ne.s1) then
!         write(*,*)'3X *** Warning %contyp index 10 not correct'
!      endif
!   enddo
! these count the sum of element and pair stoichiometries for a quad
!   fyp=zero
!----------------------------------------------------
! the array species in each sublattice will have missing values
!----------------------------------------------------
! we must calculate a number of auxilliary fraction variables from the
! site fractions using mqmqa_data%contyp
!   do s1=1,ncon
!      write(*,14)'3X %%contyp: ',s1,(mqmqa_data%contyp(s7,s1),s7=1,14),&
!           trim(connames(s1))
14    format(a,i3,1x,4i2,1x,i3,1x,4i3,1x,i3,1x,4i3,1x,a)
!   enddo
   mpj=mqmqa_data%npair
   if(ddebug) write(*,15)'3X pinq: ',mpj,(mqmqa_data%pinq(s1),s1=1,mpj)
15 format(a,i3,2x,20i4)
   nspin(1)=mqmqa_data%ncon1
   nspin(2)=mqmqa_data%ncon2
!   noofpair=mqmqa_data%npair
!   write(*,'(a,2i3,2x,i3)')'3X subl const and pairs: ',nspin,mpj
   noofpair=0
! BIG LOOP OVER ALL QUADS, calculating fracions of pairs, sublattices etc
   sumfrac: do s1=1,ncon
      conname=connames(s1)
      if(mqmqa_data%contyp(10,s1).ne.s1) then
         write(*,212)s1,mqmqa_data%contyp(10,s1)
212      format('3XQ Warning: mqmqa_data%contyp(10,s1) =/= s1:',2i4)
! emergecy fix 17/12 2025 does not work 
!         mqmqa_data%contyp(10,s1)=s1
      endif
      s3=mqmqa_data%contyp(5,s1)
      typ: if(s3.gt.0) then
! AN PAIR quadrupol AA:XX, increment the pair counter
! the index of the quadrupole fraction is in ALSO in contyp(10,s1) 
!         yfrac=phvar%yfr(mqmqa_data%contyp(10,s1))
         yfrac=phvar%yfr(s1)
! Pair fractions has to be normallized later, here multiply with %pp
         noofpair=noofpair+1
         pair(s3)=pair(s3)+yfrac
         dpair(s3,s1)=one
         cpair(s3)=cpair(s3)+yfrac*mqmqa_data%pp(1,s1)
! dcpair( pairindex, quadindex )
         dcpair(s3,s1)=mqmqa_data%pp(1,s1)
! Calculating pairs
!         write(*,'(a,2i3,7F8.4)')'3X pair1: ',s1,s3,one,yfrac,pair(s3),&
!              mqmqa_data%pp(1,s1),cpair(s3),dcpair(s3,s1),dpair(s3,s1)
! all second derivatives of pair is zero
! the index of constituent in first sublattice is in %contyp(11,s1)
! ee is species index, eesub is index of species in sublattice
         ee=mqmqa_data%contyp(6,s1)
         eesub=mqmqa_data%contyp(11,s1)
         eij(1,noofpair)=eesub
! the index of constituent in second sublattice is in %contyp(12,s1)
         gg=mqmqa_data%contyp(7,s1)
         ggsub=mqmqa_data%contyp(12,s1)
         eij(2,noofpair)=ggsub
! ee and gg are pair indices, eesub and ggsub sublatice const. indices
!         write(*,50)'3X decode1: ',s1,ee,gg,eesub,ggsub
         spname1=splista(ee)%symbol
         spname2=splista(gg)%symbol
! remember which species that are used by marking them (only needed for pairs)
! this is the stoichiometric factors of the species in the pair
         fff1=2.0d0/mqmqa_data%constoi(1,s1)
         fff2=2.0d0/mqmqa_data%constoi(2,s1)
!         else
!            write(*,*)'3X contyp error 1: ',mqmqa_data%contyp(1,s1)
!            gx%bmperr=4399; goto 1000
!         endif
! SAVE the location in sublattice array of species eesub in quad s1
! eesub and ggsub are sublattice indices
! >>>>>>>>>>>>>>>>>>>>>>> .............. EQUATION B15 part 1
         
         yy1(eesub)=yy1(eesub)+fff1*yfrac
         b1iA(eesub,s1)=fff1
!         write(*,12)'3X yy1 add1:',s1,eesub,1,yy1(eesub),fff1,yfrac
! there is a single contribution from this quad to the site fractions
         b1iAB(s1)=fff1
         yy2(-ggsub)=yy2(-ggsub)+fff2*yfrac
         b2iX(-ggsub,s1)=fff2
         b2iXY(s1)=fff2
!         write(*,12)'3X yy2 add1:',s1,ggsub,2,yy2(-ggsub),fff2,yfrac
! equivalent sublattice fraction for the sublattice constituents
! >>>>>>>>>>>>>>>>>>>>>>>> .............. EQUATION B19 part 1
         ceqf1(eesub)=ceqf1(eesub)+yfrac
         ceqf2(-ggsub)=ceqf2(-ggsub)+yfrac
         dceqf1(eesub,s1)=one
         dceqf2(-ggsub,s1)=one
! Calculating ceq
!         write(*,333)'3X ceqf1e:',s1,0,0,1,eesub,ceqf1(eesub),&
!              yfrac,one,1,trim(spname1),trim(connames(s1))
!         write(*,333)'3X ceqf2e:',s1,0,0,2,ggsub,ceqf2(-ggsub),&
!              yfrac,one,2,trim(spname2),trim(connames(s1))
! end of pair summations
      else
!--------------------------------------------------------------
! this is a quadrupol AB:XY consisting of 2 or 4 pairs typ A:X and B:Y
! the pair indices in %contyp are indicated in contyp(6..9,s1)
! IT IS A BIT INVOLVED AND CAN (certainly) BE SIMPLIFIED ....
         ffem=0.5D0
         fffy=one
         yfrac=phvar%yfr(s1)
         if(mqmqa_data%contyp(9,s1).gt.0) then
! contyp(9,s1) nonzero for quadrupoles with 4 pairs A:X, A:Y, B:X, B:Y
! set ffem=0.25 if 4 pairs
            ffem=0.25D0
! set fffy=0.5 to avoid adding same fraction twice
            fffy=0.5D0
         endif
! these refer to constituent species, ff, gg in first; gg hh in second
!         ee=0; ff=0; gg=0; hh=0
! s2 loops over the species involved in the quadrupol, it can be 3 or 4
! in %contyp(1..4,s1) is indicated if same species twice (2) or not (1)
! in %constoi(1..4,s1) is the coordination number
! s2 loops positions 1..4 in contyp and constoi
! these are used to find correct stoichimetry index
! which constoi to use? AA:XY should have (1,2) and (1,3) for AA:XX and AA:YY
! which constoi to use? AB:XX should have (1,3) and (2,3) for AA:XX and BB:XX
! which constoi to use? AB:XY should have (1,3), (1,4), (2,3) and (2,4) for ...
! position 6, 7, 8, 9 are indices to pairs, s2 incremented at loop end
! in the pairs %contyp(11,pairindex) and %contyp(12,pairindex) and subl index
         once1=one; once2=one; alone1=2.0d0; alone2=2.0d0
         ffceq1=0.5D0; ffceq2=0.5D0
         pq=0; sq1=0; sq2=0
! pq are the pair indices, 2 or 4
! but below we use pq as indices to mqmqa_data ... we need pinq(pq(j))
         pq(1)=mqmqa_data%contyp(6,s1)
         pq(2)=mqmqa_data%contyp(7,s1)
! 2026-05-10 fix: pqq(1) was pinq(pq(2)) (typo, both used pq(2)).
! That mis-mapped cation 1 of every cross quad to cation 2's pair record,
! corrupting yy1, ceqf1, and the pair-entropy term.  Only had a visible
! effect when two cations share an element (NOTOK).
         pqq(1)=mqmqa_data%pinq(pq(1))
         pqq(2)=mqmqa_data%pinq(pq(2))
! here we saved A and X assuming mixing in first sublattice
! we must also save the stoichiometric factors of the sublattice species
         sq1(1)=mqmqa_data%contyp(11,pqq(1))
! fq1 this is index to %constoi for this sublattice constituent
         fq1(1)=1
         sq2(1)=mqmqa_data%contyp(12,pqq(1))
         fq2(1)=3
         if((mqmqa_data%contyp(1,s1).eq.2)) then
! quadruplet AA:XY, pairs AA:XX and AA:YY
! Same constituents in first sublattice, indices in %contyp(11, %contyp(6,s1))
!                                               and %contyp(12, %contyp(7,s1))
! mixing in second sublattice, same constituent twice in first
            sq1(2)=sq1(1)
            fq1(2)=fq1(1)
! replace stoichiometric factor
            fq2(1)=2
            sq2(2)=mqmqa_data%contyp(12,pqq(2))
            fq2(2)=3
            alone2=one
            nomix=1
!            write(*,'(a,2i3,2x,2i3)')'3X mixing in 2: ',sq1,sq2
         elseif(abs(mqmqa_data%contyp(3,s1)).eq.2) then
! quadrupole AB:XX, first pair AA:XX, second BB:XX
! Same constituents in second sublattice, indices in %contyp(11, %contyp(6,s1))
!                                                and %contyp(12, %contyp(7,s1))
! mixing in first sublattice, same constituent twice in second
            sq2(2)=sq2(1)
            fq2(2)=fq2(1)
! add second sublattice constituent twice
            sq1(2)=mqmqa_data%contyp(11,pqq(2))
            fq1(2)=2
            alone1=one
            nomix=2
!            write(*,'(a,2i3,2x,2i3)')'3X mixing in 1: ',sq1,sq2
         else
! quadupole AB:XY, 4 pairs used, AA:XX; AA:YY; BB:XX BB:YY
! 4 pairs, we have to add 2 more
            pq(3)=mqmqa_data%contyp(8,s1)
            pq(4)=mqmqa_data%contyp(9,s1)
            pqq(3)=mqmqa_data%pinq(pq(3))
            pqq(4)=mqmqa_data%pinq(pq(4))
            sq1(2)=mqmqa_data%contyp(11,pqq(3))
! 
            fq1(2)=2
            fq2(2)=4
! I am not sure how the pairs are arranged 
! but testing 3 pairs the sublattice constituent must be different
            if(sq1(2).eq.sq1(1)) sq1(2)=mqmqa_data%contyp(11,pqq(2))
            sq2(2)=mqmqa_data%contyp(12,pqq(2))
            if(sq2(2).eq.sq2(1)) sq2(2)=mqmqa_data%contyp(12,pqq(2))
            alone1=one; alone2=one
            nomix=4
!            write(*,*)'3X reciprocal cluster',mqmqa_data%contyp(2,s1)
         endif
!         write(*,313)'3X pq mm: ',s1,pq,pqq,sq1,sq2,fq1,fq2
! contribution from all pairs included in this quadruple, nonzero pq
         pqloop: do s2=1,4
!            write(*,'(a,2i3)')'3x pqloop: ',s2,pq(s2)
            if(pq(s2).eq.0) exit pqloop
            pair(pq(s2))=pair(pq(s2))+ffem*yfrac
            dpair(pq(s2),s1)=ffem
! EMERGENCY, how to know which %pp to use for each pair???
! modified in gtp3B to ensure that pairs are correlated with %constoi ??
! s2 is assumed to be %pp index, pq(s2) constittuent index ...
            cpair(pq(s2))=cpair(pq(s2))+yfrac*mqmqa_data%pp(s2,s1)
! dcpair( pairindex, quadindex )
            dcpair(pq(s2),s1)=mqmqa_data%pp(s2,s1)
!            write(*,'(a,3i3,2F10.7)')'3X dcpair2: ',pq(s2),s1,s2,&
!                 yfrac,dcpair(pq(s2),s1)
! Calculating pairs in SNN
!            write(*,'(a,3i3,6F10.6)')'3X pair2: ',s1,s2,pq(s2),ffem,yfrac,&
!                 pair(pq(s2)),mqmqa_data%pp(s2,s1),cpair(pq(s2)),&
!                 dcpair(pq(s2),s1)
         enddo pqloop
!         write(*,'(a,i3,2x,2i3,2x,2i3)')'3X sqi: ',s1,sq1,sq2
         s7=0
         subloop: do s2=1,2
! For the site fractions and equivalent fraction ceqfi we have to
! extract all constituent species of the quadrupol s1 using the pair s3
! divided by with the coordination factor in s2 for quadrupol s1
! the species in first sublattice of the pair
            if(sq1(s2).le.0) then
               write(*,*)'3X no constituent in first sublattice!!!',s1,s2,sq1
               stop
            else
! We have to use the correct sublattice index and coordination factor !!
! eesub should be in mqmqa_data%contyp(10+s2,s1) ??  What is sq1(s2)?
               eesub=sq1(s2)
               eesub=mqmqa_data%contyp(10+s2,s1)
!                    write(*,'(a,3i3,F8.3)')'3X sublattice index: ',&
!                    eesub,sq1(s2),fq1(s2),mqmqa_data%constoi(s2,s1)
! SAVE the sublattice location of species eesub for quad s1
               fff1=fffy*alone1/mqmqa_data%constoi(fq1(s2),s1)
               yy1(eesub)=yy1(eesub)+fff1*yfrac
! Claude 2026.10.15: += as the same constituent can occur twice
               b1iA(eesub,s1)=b1iA(eesub,s1)+fff1
!               write(*,13)'3X yy1 add2:',s1,s2,eesub,yy1(eesub),fff1*yfrac,&
!                    fff1,yfrac,fffy,alone1,mqmqa_data%constoi(fq1(s2),s1)
! there can be more than one contribution to site fraction from this quad
! Claude 2026.10.15: always add, also when nomix=1 (same constituent twice)
! as yy1 and sum1AB include both contributions
               b1iAB(s1)=b1iAB(s1)+fff1
               ceqf1(eesub)=ceqf1(eesub)+fffy*ffceq1*yfrac
               dceqf1(eesub,s1)=dceqf1(eesub,s1)+fffy*ffceq1
            endif
!---------- second sublattice
            if(sq2(s2).gt.0) then
! constituent index is negative in second sublattice!!
               write(*,*)'3X no constituent in second sublattice!!!',s1,s2,sq2
               write(*,14)'3X %contyp: ',s1,(mqmqa_data%contyp(s7,s1),s7=1,14)
               gx%bmperr=4399; goto 1000
            else
! NOW the species in second sublattice of the pair NOTE negative
               ggsub=sq2(s2)
! SAVE the sublattice location of species eesub  and ggsub for quad s1
! fq1(s2) specify stoichiometry index of const. in 1st sublattice in AB/XY
! the species indexing in %contyp(11..14) is the same as for %constoi(1..4)
! fq2(s2) specify stoichiometry index of const. in 2nd sublattice in AB/XY
               fff2=fffy*alone2/mqmqa_data%constoi(fq2(s2),s1)
               yy2(-ggsub)=yy2(-ggsub)+fff2*yfrac
!               write(*,13)'3X yy2 add2:',s1,ggsub,s2,yy2(-ggsub),fff2,yfrac,&
!                    fffy,alone2,mqmqa_data%constoi(fq2(s2),s1)
! Claude 2026.10.15: += as the same constituent can occur twice
               b2iX(-ggsub,s1)=b2iX(-ggsub,s1)+fff2
! Claude 2026.10.15: always add, also when nomix=2 (same constituent twice)
! as yy2 and sum2XY include both contributions
               b2iXY(s1)=b2iXY(s1)+fff2
! equivalent site fraction, each mixing element will be counted twice
! for quadrupole with 4 pairs fffy=0.25; otherwice 0.5
! >>>>>>>>>>>>>>>>>>> ................ EQUATION B17 part 2
               ceqf2(-ggsub)=ceqf2(-ggsub)+fffy*ffceq2*yfrac
               dceqf2(-ggsub,s1)=dceqf2(-ggsub,s1)+fffy*ffceq2
!               write(*,333)'3X ceqf1q:',s1,0,s3,1,eesub,ceqf1(eesub),&
!                    yfrac,fffy*ffceq1,1,trim(spname1),trim(connames(s1))
!               write(*,333)'3X ceqf2q:',s1,0,s3,2,ggsub,ceqf2(-ggsub),&
!                    yfrac,fffy*ffceq2,2,trim(spname2),trim(connames(s1))
! increment s2 for next pair in quadrupole s1
               endif
            enddo subloop
         endif typ
! problem with pair fractions ...
!         do s3=1,mpj
!            write(*,'(a,2i3,5F10.7)')'3X loop:',s1,s3,(dpair(s3,s2),s2=1,ncon)
!            write(*,'(a,2i3,5F10.7)')'3X loop:',s1,s3,(dcpair(s3,s2),s2=1,ncon)
!         enddo
      enddo sumfrac
!      write(*,*)'3X sumfrac done'
!
!------------------------------ end BIG LOOP over all quads
!      do s3=1,nspin(1)
!         write(*,342)'3X b1iA(m,n):',s3,s1,(b1iA(s3,s4),s4=1,ncon)
!      enddo
!      write(*,341)'3X b1iAB(n)    :',s1,(b1iAB(s4),s4=1,ncon)
!      do s3=1,nspin(2)
!         write(*,342)'3X b2iX(m,n):',s3,s1,(b2iX(s3,s4),s4=1,ncon)
!      enddo
!      write(*,341)'3X b2iXY(n)    :',s1,(b2iXY(s4),s4=1,ncon)
!      write(*,340)'3X yy1: ',(yy1(s4),s4=1,3)
!      write(*,340)'3X yy2: ',(yy2(s4),s4=1,3)

! debug listings:
!   write(*,*)'3X summed all amounts, next normallize'
!   write(*,720)'3X contyp:  ',0,((mqmqa_data%contyp(s2,s1),s2=11,14),s1=1,ncon)
!      write(*,200)'3X p_AB/XY:',(phvar%yfr(s1),s1=1,ncon)
!      write(*,200)'3X n1     :',(yy1(s1),s1=1,nspin(1))
!      write(*,200)'3X n2     :',(yy2(s1),s1=1,nspin(2))
!      write(*,200)'3X pairs  :',(pair(s1),s1=1,noofpair)
!      write(*,200)'3X cpairs :',(cpair(s1),s1=1,noofpair)
!      do s1=1,noofpair
!         write(*,200)'3X dcpairs:',(dcpair(s1,s2),s2=1,ncon)
!      enddo
!      write(*,200)'3X ceqf1  :',(ceqf1(s1),s1=1,nspin(1))
!      write(*,200)'3X ceqf2  :',(ceqf2(s1),s1=1,nspin(2))
!   stop
!   do s3=1,nspin(1)
!      write(*,342)'3X b1iA(m,n):',s3,s1,(b1iA(s3,s4),s4=1,ncon)
!   enddo
!   write(*,341)'3X b1iAB(n)    :',s1,(b1iAB(s4),s4=1,ncon)
!   do s3=1,nspin(2)
!      write(*,342)'3X b2iX(m,n):',s3,s1,(b2iX(s3,s4),s4=1,ncon)
!   enddo
!   write(*,341)'3X b2iXY(n)    :',s1,(b2iXY(s4),s4=1,ncon)
!-------------- we have extracted all comp.variables and their deriv wrt quads
! Now sum amounts and normallize
!
! NOTE in b1iA and b1iA the first index is subl.const, second is quad 
!    sometimes I mix them up ...
!
!   write(*,*)'Sublattice fractions and detivatives:
! first sublattice
   sum1AB=zero
!   write(*,*)'3X nspin: ',nspin
   do s1=1,nspin(1)
      sum1AB=sum1AB+yy1(s1)
!      write(*,88)'3X subl: ',s1,yy1(s1),(b1iA(s1,s2),s2=1,ncon)
   enddo
!   write(*,'(a,F7.3,a)')'3X sum1AB: ',sum1AB
   do s1=1,nspin(1)
      yy1(s1)=yy1(s1)/sum1AB
   enddo
! second sublattice
   sum2XY=zero
   do s1=1,nspin(2)
      sum2XY=sum2XY+yy2(s1)
!      write(*,88)'3X sub2: ',s1,yy2(s1),(b2iX(s1,s2),s2=1,ncon)
   enddo
   do s1=1,nspin(2)
      yy2(s1)=yy2(s1)/sum2XY
   enddo
!   write(*,*)'3X nspin2: ',nspin
! derivatives of sublattice fractions wrt quads
   all2=ncon*(ncon+1)/2
   d2yy1(1:nspin(1),1:all2)=zero
   dummy1=one/sum1AB**2
! ixsym finds the sequential storage place of (i,j) in a symmetrical array
!   write(*,538)ncon,ixsym(ncon,ncon),ixsym(5,3),nspin
!
!   write(*,*)'3X d2yy1 size: ',fz,fq*(fq+1)/2,fz*fq*(fq+1)/2,all2
      yder1: do s1=1,nspin(1)
      do s2=1,ncon
! b1iAB may contain contributions from two constituents in same quad
         dyy1(s1,s2)=(b1iA(s1,s2)-yy1(s1)*b1iAB(s2))/sum1AB
!         cycle yder1
! this gives phase matrix singuler
         do s3=1,ncon
            d2yy1(s1,ixsym(s2,s3))=&
                 (-b1iA(s1,s2)*b1iAB(s3)-b1iA(s1,s3)*b1iAB(s2)+&
                 2.0D0*yy1(s1)*b1iAB(s2)*b1iAB(s3))*dummy1
!            write(*,19)'3X dyy: ',s1,s2,s3,b1iA(s1,s2),b1iAB(s3),&
!                 b1iA(s1,s3),b1iAB(s2),2.0D0*yy1(s1),d2yy1(s1,ixsym(s2,s3))
         enddo
! try ... gives also phase matrix singular ...
!         d2yy1(s1,s1)=one/yy1(s1)
      enddo
   enddo yder1
! debug
!   do s1=1,nspin(1)
!      do s3=s1,all2
!         s8=ixsym(s3,s1)
!        write(*,'(a,4i4,1pe12.4)')'3X mqmqa d2yy1: ',s1,s3,s8,all2,d2yy1(s1,s8)
!         write(*,87)'3X d2yyj: ',1,s1,(d2yy1(s1,s2),s2=1,all2)
!      enddo
!   enddo
   d2yy2(1:nspin(2),1:all2)=zero
   dummy1=one/sum1AB**2
   yder2: do s1=1,nspin(2)
! the line below works when there are no SRO quads (species)
!      dyy2(s1,s1)=one; cycle yder2
! below needed when yy2 calculated from quads
      do s2=1,ncon
! b2iXY may contain contributions from two constituents in same quads
         dyy2(s1,s2)=(b2iX(s1,s2)-yy2(s1)*b2iXY(s2))/sum2XY
! skip second derivatives (was "cycle yder2" which left dyy2(s1,2:ncon) unset)
         cycle
         do s3=1,ncon
            if(nspin(2).eq.1) then
! single sublattice fractions should not have any second derivaties ??
               d2yy2(s1,ixsym(s2,s3))=zero
            else
! appoximate ...
               d2yy2(s1,ixsym(s2,s3))=&
                    (-b2iX(s1,s2)*b2iXY(s3)-b2iX(s1,s3)*b2iXY(s2)+&
                    2.0D0*yy2(s1)*b2iXY(s2)*b2iXY(s3))*dummy1
            endif
         enddo
      enddo
   enddo yder2
!   do s1=1,nspin(2)
!      write(*,87)'3X d2yyj: ',2,s1,(d2yy2(s1,s2),s2=1,all2)
!   enddo
! ------------------------------------------
! calculate sublattice sites related to formula units
!   dummy1=invnorm/(sum1AB+sum2XY)
!   sum1AB=sum1AB*dummy1
!   sum2XY=sum2XY*dummy1
!   sum1AB=invnorm*sum1AB
!   sum2XY=invnorm*sum2XY
! We have to sum and normalize cpair
   cpairsum=zero
   dcpairsum=zero
   dp=zero
   do s1=1,noofpair
      spair(s1)=cpair(s1)
      cpairsum=cpairsum+cpair(s1)
      do s2=1,ncon
         dcpairsum(s2)=dcpairsum(s2)+dcpair(s1,s2)
         dp(s1,s2)=dcpair(s1,s2)
      enddo
   enddo
!   write(*,'(a,F10.6,2x,10(F8.4))')'3X cpsum:',cpairsum,&
!        (dcpairsum(s2),s2=1,ncon)
   do s1=1,noofpair
      cpair(s1)=cpair(s1)/cpairsum
      do s2=1,ncon
         dcpair(s1,s2)=(cpairsum*dp(s1,s2)-spair(s1)*dcpairsum(s2))/cpairsum**2
      enddo
! replacing pair here creates problems .... do it later
!      pair(s1)=cpair(s1)
! Calculate derivatives of pairs wrt quads, NEEDED FOR REFERENCE STATE
   enddo
!   do s1=1,noofpair
!      write(*,119)'3X cpair: ',s1,cpair(s1),(dcpair(s1,s2),s2=1,ncon)
!   enddo
!
!   check pairs are unity ... this pair fraction is wrong anyway ...
!   write(*,*)'3X pair fractions and derivatives:'
   dummy1=zero
! loop over all pairs
   do s1=1,noofpair
! Check sum is unity
      dummy1=dummy1+pair(s1)
!      write(*,120)s1,pair(s1),(dpair(s1,s2),s2=1,ncon)
   enddo
   if(abs(dummy1-one).gt.1.0D-12) then
      write(*,*)'3X pair fractions does not add up to unity',dummy1
      write(*,'(a,10F7.4)')'3X pf: ',(pair(s1),s1=1,noofpair)
      gx%bmperr=4399; goto 1000
   endif
!
! NOW list the Charge Equivalent Fractions, related to sublattices
!   write(*,*)'3X Charge Equivalent fractions and derivatives:'
   dummy1=zero
   do s1=1,nspin(1)
! Check sum is unity
      dummy1=dummy1+ceqf1(s1)
!      write(*,81)'3X ceqf:',1,ceqf1(s1),(dceqf1(s1,s2),s2=1,ncon)
   enddo
   if(abs(dummy1-one).gt.ceqferr) then
      write(*,*)'3X Sum of charge equivalent fractions on subl 1 not 1:',dummy1
      write(*,'(a,7(F10.7))')'3X ceqf1: ',(ceqf1(s2),s2=1,nspin(1))
! assume this will be the fixed when converged ....
!      gx%bmperr=4399; goto 1000
   endif
   dummy1=zero
   do s1=1,nspin(2)
! Check sum is unity
      dummy1=dummy1+ceqf2(s1)
!      write(*,81)'3X ceqf:',2,ceqf2(s1),(dceqf2(s1,s2),s2=1,ncon)
   enddo
   if(abs(dummy1-one).gt.ceqferr) then
      write(*,*)'3X Sum of charge equivalent fractions on subl 2 not 1',dummy1
      write(*,'(a,7(F10.7))')'3X ceqf2: ',(ceqf2(s2),s2=1,nspin(2))
! assume this will be the fixed when converged ....
!      gx%bmperr=4399; goto 1000
   endif
!   write(*,*)'3X all normallized fractions calculated'
!   write(*,*)'3X error return as unfinished'
!   gx%bmperr=4399
!   goto 1000
!---------------------------------------------------------------------------
! 2021.08.24 derivatives of site fractions wrt quadrupoles??
!---------------------------------------------------------------------------
!   write(*,*)'3X quitting as not finished below'
!   gx%bmperr=4399
!   goto 1000
! fraction listings
!   write(*,200)'3X p_AB/XY:',(phvar%yfr(s1),s1=1,ncon)
!   write(*,200)'3X sites/FU  :',sum1AB,sum2XY
!   write(*,200)'3X y1     :',(yy1(s1),s1=1,nspin(1))
!   write(*,200)'3X y2     :',(yy2(s1),s1=1,nspin(2))
!   do s1=1,nspin(1)
!      write(*,202)'3X dy1/dpi:',s1,(dyy1(s1,s2),s2=1,ncon)
!   enddo
!   do s1=1,nspin(2)
!      write(*,202)'3X dy2/dpi:',s1,(dyy2(s1,s2),s2=1,ncon)
!   enddo
! same as above
!   write(*,200)'3X w_A/B  :',(pair(s1),s1=1,noofpair)
!   write(*,200)'3X ceqf1  :',(ceqf1(s1),s1=1,nspin(1))
!   write(*,200)'3X ceqf2  :',(ceqf2(s1),s1=1,nspin(2))
!   write(*,*)'3X now the entropy: >>>>>>>>>>>>>'
!--------------------------------------------------------------------------
! Problems here!!
! COPY ALL FRACTIONS VARIABLES AND DERIVATIVES TO MQMQAF for use in parameters
! allocate all arrays
   if(.not.allocated(phvar%mqmqaf%yy1)) then
! allocate first time only!!
! mqf is phvar%mqmqaf
      phvar%mqmqaf%nquad=ncon; phvar%mqmqaf%npair=noofpair; 
      phvar%mqmqaf%ns1=nspin(1); phvar%mqmqaf%ns2=nspin(2)
!      write(*,207)nspin(1),nspin(2),ncon,noofpair
      allocate(phvar%mqmqaf%yy1(nspin(1)))
      allocate(phvar%mqmqaf%yy2(nspin(2)))
      allocate(phvar%mqmqaf%dyy1(nspin(1),ncon))
      allocate(phvar%mqmqaf%dyy2(nspin(2),ncon))
      allocate(phvar%mqmqaf%d2yy1(nspin(1),ncon*(ncon+1)/2))
      allocate(phvar%mqmqaf%d2yy2(nspin(2),ncon*(ncon+1)/2))
      allocate(phvar%mqmqaf%ceqf1(nspin(1)))
      allocate(phvar%mqmqaf%ceqf2(nspin(2)))
      allocate(phvar%mqmqaf%dceqf1(nspin(1),ncon))
      allocate(phvar%mqmqaf%dceqf2(nspin(2),ncon))
      allocate(phvar%mqmqaf%pair(noofpair))
      allocate(phvar%mqmqaf%dpair(noofpair,ncon))
!      write(*,*)'3XQ allocation of d2yy2:',size(phvar%mqmqaf%d2yy2)
!   else
!      write(*,*)'3X copying data to phvar%mqmqaf arrays'
   endif
!   write(*,*)'3X mqf arrays allocated'
!   mqf=>phvar%mqmqaf
!
!   write(*,*)'3X d2yy1: ',nspin(1),all2,size(phvar%mqmqaf%d2yy1)
!   write(*,*)'3X d2yy1: ',nspin(1),all2,nspin(1)*all2
   phvar%mqmqaf%yy1(1)=yy1(1)
   do s1=1,nspin(1)
     phvar%mqmqaf%yy1(s1)=yy1(s1)
     phvar%mqmqaf%ceqf1(s1)=ceqf1(s1)
      do s2=1,ncon
         phvar%mqmqaf%dyy1(s1,s2)=dyy1(s1,s2)
         phvar%mqmqaf%dceqf1(s1,s2)=dceqf1(s1,s2)
      enddo
      do s3=s1,ncon
         s8=ixsym(s3,s1)
!         write(*,'(a,2i3,3i4)')'3X mqmqa: ',s1,s3,s8,ncon*(ncon+1)/2,all2
!         phvar%mqmqaf%d2yy1(s1,ixsym(s3,s2))=d2yy1(s1,ixsym(s3,s2))
! This statement kills whole subroutine
         phvar%mqmqaf%d2yy1(s1,s8)=d2yy1(s1,s8)
      enddo
  enddo
!
!  write(*,771)nspin(1),nspin(2),ncon
   do s1=1,nspin(2)
      phvar%mqmqaf%yy2(s1)=yy2(s1)
      phvar%mqmqaf%ceqf2(s1)=ceqf2(s1)
      do s2=1,ncon
         phvar%mqmqaf%dyy2(s1,s2)=dyy2(s1,s2)
         phvar%mqmqaf%dceqf2(s1,s2)=dceqf2(s1,s2)
      enddo
!****************************************************************
!      write(*,*)'3XQ line 757 skipping a 2nd derivative'
!****************************************************************
      do s3=s1,ncon
         s8=ixsym(s3,s1)
! large dimension problem here ixsym is a function to access a symetric array
!         write(*,671)s1,s3,s8,ixsym(s1,s8),size(d2yy2)
!         phvar%mqmqaf%d2yy2(s1,s8)=d2yy2(s1,ixsym(s1,s8))
         line757=max(line757,s1*ixsym(s1,s8))
      enddo
   enddo
!   write(*,*)'3XQ line 771: ',line757,s1*ixsym(s1,s8)
!   do s1=1,noofpair
! this will later be replaced by cpair!! for entropy the old pair works better
!      phvar%mqmqaf%pair(s1)=pair(s1)
!      do s2=1,ncon
!         phvar%mqmqaf%dpair(s1,s2)=dcpair(s1,s2)
! try using dpair ....
!         phvar%mqmqaf%dpair=dpair(s1,s2)
!      enddo
!   enddo
!   write(*,777)'3X mqf sub1 1 copied:',(phvar%mqmqaf%yy1(s1),s1=1,nspin(1))
!   write(*,777)'3X mqf sub1 2 copied:',(phvar%mqmqaf%yy2(s1),s1=1,nspin(2))
!   write(*,777)'3X mqf pair copied:',(phvar%mqmqaf%pair(s1),s1=1,noofpair)
!   do s1=1,noofpair
!   write(*,777)'3X mqf dpair:',phvar%mqmqaf%pair(s1),&
!        (phvar%mqmqaf%dpair(s1,s2),s2=1,ncon)
!   enddo
!---------------------------------------------------------------------------
! ENTROPY CALCULATION
!---------------------------------------------------------------------------
! separate documentation, i,j in first subl, k,l in second subl
! p_ijkl is cluster fraction; x_i site fraction; v_ik pair fraction
! w_i coordination equivalent site fraction;
! \sum_i y'_i ln(y'_i) + \sum_j y"_j ln(y"_j)+        subattice fractions
!
! \sum_i\sum_k v_ik ln(v_ik/(w_i w_k))+                 pair fractions
!
! \sum_i\sum_k p_iikk ln(p_iikk/((v^4_ik/(w^2_i w^2_k)))+           
! \sum_i\sum_j\sum_k p_ijkk ln(p_ijkk/(2(v^2_ik v^2_jk)/(w_i w_j w^2_k)))+  
! \sum_i\sum_k\sum_l p_iikl ln(p_iikl/(2(v^2_ik v^2_il)/(w^2_i w_k w_l)))+
! \sum_i\sum_j\sum_k\sum_l p_ijkl ln(
!                         p_ijkl/(4(v_ik v_il v_jk v_jl)/(w_i w_j w_k w_l)))
!---------------------------------------------------------------------------
! Discovered 21/10/20 with help by Mac Poschmann:
! The entropy is distributed on the quads, dS/dquad is the sum of
! the entropy contribution from sublattices, pairs and the quads
! is related to each separate quad!  Use the dyy1(*,quadindex) etc
!-----------------------------------------------------------------
! Here we calculate for one formula unit (FU) of the phase
! at the end we multiply with current number of atomes/FU
!-----------------------------------------------------------------
!
   ssub=zero; dssub=zero
   dvvv(1:ncon,1:ncon)=zero
   if(moded.gt.1) then
      cy1(1:nspin(1),1:ncon)=zero; cy2(1:nspin(2),1:ncon)=zero
      cpr(1:noofpair,1:ncon)=zero
      cc1(1:nspin(1),1:ncon)=zero; cc2(1:nspin(2),1:ncon)=zero
   endif
!   write(*,'(a,6(1pe12.4))')'3X quads: ',(phvar%yfr(q1),q1=1,ncon)
! NEW CODE, loop over all quads
   qsub: do q1=1,ncon
! Entropy from sublattices
      tsub=zero
! replace dsub with dvvv
      s7=0
      quady: do s1=1,4
! Entropy contribution from sublattice constituents for the quad
         s7=s7+1
         s2=mqmqa_data%contyp(10+s1,q1)
         fqq=one
         if(s2.gt.0) then
! Specie in first sublattice >0, if a single species fqq=2
            if(mqmqa_data%contyp(1,q1).eq.2) fqq=2.0d0
            tsub=tsub+fqq*log(yy1(s2))/mqmqa_data%constoi(s7,q1)
            if(moded.gt.1) cy1(s2,q1)=cy1(s2,q1)+&
                 fqq/mqmqa_data%constoi(s7,q1)
!            write(*,700)'3X ssub1: ',q1,s1,s2,s7,tsub,&
!                 fqq*log(yy1(s2))/mqmqa_data%constoi(s7,q1),fqq,yy1(s2),&
!                 mqmqa_data%constoi(s7,q1)
! the derivative of fqq*log(yy1(s2))/mqmqa_data%constoi wrt all quads!
            do s3=1,ncon
               dvvv(s3,q1)=dvvv(s3,q1)+&
                    fqq*dyy1(s2,s3)/(yy1(s2)*mqmqa_data%constoi(s7,q1))
!               write(*,706)'3X dvvv1: ',q1,s2,s3,dvvv(s3,q1)
            enddo
         elseif(s2.lt.0) then
! if a single species in second sublattice fqq=2
            if(mqmqa_data%contyp(s1,q1).eq.2) fqq=2.0d0
            tsub=tsub+log(yy2(-s2))/mqmqa_data%constoi(s7,q1)
            if(moded.gt.1) cy2(-s2,q1)=cy2(-s2,q1)+&
                 one/mqmqa_data%constoi(s7,q1)
! the derivative of fqq*log(yy2(s2))/mqmqa_data%constoi wrt all quads!
            do s3=1,ncon
               dvvv(s3,q1)=dvvv(s3,q1)+&
                    fqq*dyy2(-s2,s3)/(yy2(-s2)*mqmqa_data%constoi(s7,q1))
!               write(*,706)'3X dvvv2: ',q1,s2,s3,dvvv(s3,q1)
            enddo
         else
! no more sublattice constituents
            exit quady
         endif
! exit if this is a pair
         if(mqmqa_data%contyp(5,q1).gt.0) exit quady
      enddo quady
! first derivatives, dSsub/dquad
      lsub(q1)=tsub
      ssub=ssub+phvar%yfr(q1)*tsub
!      write(*,702)'3X ssub2: ',q1,ssub,phvar%yfr(q1),tsub
   enddo qsub
! correct first derivatives with respect to quads using dvvv
!   do q1=1,ncon
!      write(*,701)'3X dvvv: ',(dvvv(s1,q1),s1=1,ncon)
!   enddo
   do q1=1,ncon
      dssub(q1)=lsub(q1)
! add on all derivatives wrt q1 from other entropy terms 
      do s1=1,ncon
         dssub(q1)=dssub(q1)+phvar%yfr(s1)*dvvv(s1,q1)
      enddo
   enddo
! OK here
!   write(*,701)'3X dssub: ',(dssub(q1),q1=1,ncon)
!   write(*,701)'3X SSUB:',ssub,ssub*phvar%amfu,phvar%amfu,phvar%abnorm(1),&
!        phvar%amfu*phvar%abnorm(1)
!   stop
!===============
! skip the pair and quad contributions
!   write(*,*)'3X Done sublattice entropy, skipping rest',squad
!   goto 900
!
!-------------------------------------------------------
! pair entropy
   send=zero; dsend=zero
   quadcef: do q1=1,ncon
      tend=zero
! loop of all pairs of this quad
      s1=5
!      allpairs: do while(.TRUE. .and. s1.lt.10)
      allpairs: do while(.TRUE. .and. s1.lt.9)
! mqmqa_data%contyp(5,q1) is nonzero if the quad is a pair
         s2=mqmqa_data%contyp(s1,q1)
         if(s1.eq.5 .and. s2.ne.0) then
! the quad q1 is a pair with index s2, only one calculation with s2=q1
            fqq=4.0D0
            s1=10
         else
            s1=s1+1
            s2=mqmqa_data%contyp(s1,q1)
! s2 is now the index a pair in this SNN quad is in %contyp(6..9,q1) 
! exit here ifthere is no pair
            if(s2.eq.0) exit allpairs
! fqq depends on q1
            fqq=1.0D0
            if(mqmqa_data%contyp(1,q1).eq.2) then
               fqq=2.0D0
            elseif(mqmqa_data%contyp(3,q1).eq.-2) then
               fqq=2.0D0
            endif
         endif
! Here s2 is a pair of the quadrupole q1.  The pair fraction is pair(s2)
! which should be divided by ceqf1(1,s2)*ceqf2(2,s2)
! The logarithm should be multiplied by qfnnsnn for the pair.  no more??
! Entropy: quadfrac*\sum_s2 fqq*ln( pair(s2)/v_s2k/(w_i w_k))/%qfnnsnn(s2)
! MAYBE save values of "pair/(ceqf1*ceqf2)" and derivaties for later use??
! REMEMBER ceqf1 is equivalent sublattice fraction ... what is eij(1,s2)??
! eij(1..2,s2) are species in first and second sublattice of the pair
! BUT they are now in %contype(11,s2) and %contyp(12,s2) ???
! KEEP eij as it is used as link from pair to sublattice constituents
!         write(*,'(a,i3,2x,2i3,2x,2i3)')'3X keep eij?: ',s2,eij(1,s2),&
!              eij(2,s2),mqmqa_data%contyp(11,s2),mqmqa_data%contyp(12,s2)
         ee=eij(1,s2); gg=-eij(2,s2)
         dq1=ceqf1(ee)*ceqf2(gg)
         mulceq(s2)=dq1
         endkvot(s2)=pair(s2)/dq1
         fqq=fqq/mqmqa_data%qfnnsnn(s2)
! >>>>>>>>>>>>>>>>  ............. EQUATION B21 2nd line first half
! This is the entropy contribution from a pair of this quad
! %qfnnsnn is read from database
! %dfnnsnn can be different for different pairs, composition dependence???
! But it should be a sum? or is that taken care of by the sum over p_AB/XY ??
         tend=tend+fqq*log(endkvot(s2))
         if(moded.gt.1) then
            cpr(s2,q1)=cpr(s2,q1)+fqq
            cc1(ee,q1)=cc1(ee,q1)-fqq
            cc2(gg,q1)=cc2(gg,q1)-fqq
         endif
!         write(*,421)'3X pairs: ',q1,s1,s2,tend,endkvot(s2),&
!              fqq/mqmqa_data%qfnnsnn(s2),fqq,mqmqa_data%qfnnsnn(s2)
! first derivatives, note multiplied by p_AB/XY ....
         do s3=1,ncon
            if(s3.eq.q1) dsend(s3)=dsend(s3)+fqq*log(endkvot(s2))
            dsend(s3)=dsend(s3)+fqq/endkvot(s2)*(&
                 dpair(s2,q1)/(mulceq(s2))**2-&
                 2.0d0*pair(s2)/mulceq(s2)**4*(&
                 ceqf1(ee)*dceqf2(gg,q1)+dceqf1(ee,q1)*ceqf2(gg)))
! skip 2nd derivatives ...
         enddo
      enddo allpairs
! Finally we must multiply the tend with the quad fraction
      send=send+phvar%yfr(q1)*tend
! derivatives of send wrt quad
   enddo quadcef
!
! ternary error before this
!   write(*,600)'3X SEND: ',send,(dsend(s1),s1=1,ncon)
!========================================================================
! skip quad entropies
!   write(*,*)'3X done pair entropies'
!   write(*,*)'3X skipping quad entropies'
!   goto 900
!========================== begin loop for all quads
!   write(*,*)'3X quadropole entropies:'
!   do s1=1,noofpair
!      write(*,440)'3X dpair/dq: ',q1,(dpair(s1,s2),s2=1,ncon)
!   enddo
   squad=zero; dsquad=zero
   dchain=zero  
! 2026-05-11 diag: track would-be chain-rule contribution to dsquad
! replaced s1 by q1
   quadloop: do q1=1,ncon
      if(q1.ne.mqmqa_data%contyp(10,q1)) then
! TEST: the value in contyp(10,q1) should be q1 ...  260111/BoS WHY??
         write(*,441)q1,mqmqa_data%contyp(10,q1),mqmqa_data%contyp(14,q1)
441      format('3XQ problems in %contyp with quad indexing:',3i5)
!         gx%bmperr=4399; goto 1000
      endif
      lsub=zero
! New code for the general case
!                  p_i
! p_i * log( ------------------------------------)
!               xi_A/X*xi_B/X*xi_B/X*xi_B/Y
!               ---------------------------
!                  w_A * w_B * w_X * w_Y
!
      s1=mqmqa_data%contyp(5,q1)
      if(s1.gt.0) then
! this is a pair
         pair1=s1
         pair2=pair1
         pair3=pair1
         pair4=pair1
         ee=eij(1,pair1)
         ff=ee
         gg=-eij(2,pair1)
         hh=gg
! before adding this write statement hh was sometines not same as gg
! as it should be SUCK
!         write(*,*)'3X gg hh: ',gg,hh,ceqf2(gg),ceqf2(hh)
         fqq=one
!         write(*,'(a,10i3)')'3X quad1: ',q1,pair1,pair2,pair3,pair4,ee,ff,gg,hh
      elseif(mqmqa_data%contyp(9,q1).eq.0) then
! here either ee=ff or gg=hh
         pair1=mqmqa_data%contyp(6,q1)
         pair2=pair1
         ee=eij(1,pair1)
         gg=-eij(2,pair1)
         pair3=mqmqa_data%contyp(7,q1)
         pair4=pair3
         ff=eij(1,pair3)
         hh=-eij(2,pair3)
         fqq=2.0d0
!         write(*,'(a,10i3)')'3X quad2: ',q1,pair1,pair2,pair3,pair4,ee,ff,gg,hh
      else
! all ee, ff, gg, hh should be different, not certain if they are
         pair1=mqmqa_data%contyp(6,q1)
         ee=eij(1,pair1)
         gg=-eij(2,pair1)
         pair2=mqmqa_data%contyp(7,q1)
         ff=eij(1,pair2)
         hh=-eij(2,pair2)
         pair3=mqmqa_data%contyp(8,q1)
         if(ee.eq.ff) ff=eij(1,pair3)
         if(gg.eq.hh) hh=-eij(2,pair3)
         pair4=mqmqa_data%contyp(9,q1)
         fqq=4.0D0
!         write(*,'(a,10i3)')'3X quad4: ',q1,pair1,pair2,pair3,pair4,ee,ff,gg,hh
      endif
!
!      write(*,'(a,8F8.4)')'3X quadx: ',pair(pair1),ceqf1(ee),&
!           pair(pair2),ceqf1(ff),pair(pair3),ceqf2(gg),pair(pair4),ceqf2(hh)
      pairceq=fqq*pair(pair1)/ceqf1(ee)*pair(pair2)/ceqf1(ff)*&
           pair(pair3)/ceqf2(gg)*pair(pair4)/ceqf2(hh)
!      write(*,'(a,9i3,1pe12.4)')'3X quadx: ',q1,pair1,pair2,pair3,pair4,&
!           ee,ff,gg,hh,pairceq
!
      squad=squad+phvar%yfr(q1)*log(phvar%yfr(q1)/pairceq)
      if(moded.gt.1) then
         cpr(pair1,q1)=cpr(pair1,q1)-one
         cpr(pair2,q1)=cpr(pair2,q1)-one
         cpr(pair3,q1)=cpr(pair3,q1)-one
         cpr(pair4,q1)=cpr(pair4,q1)-one
         cc1(ee,q1)=cc1(ee,q1)+one
         cc1(ff,q1)=cc1(ff,q1)+one
         cc2(gg,q1)=cc2(gg,q1)+one
         cc2(hh,q1)=cc2(hh,q1)+one
      endif
!      write(*,440)'3X squad: ',q1,squad,phvar%yfr(q1),pairceq
!
! New code for the general case
!                  p_i
! p_i * log( ------------------------------------)
!               xi_A/X*xi_B/X*xi_B/X*xi_B/Y
!               ---------------------------
!                  w_A * w_B * w_X * w_Y
!
! loop for derivatives
      do s1=1,ncon
         if(s1.eq.q1) lsub(s1)=log(phvar%yfr(q1)/pairceq)+one
         if(s1.eq.q1) dsquad(s1)=dsquad(s1)+log(phvar%yfr(q1)/pairceq)+one
! derivative for just q1 is OK
         lsub(s1)=lsub(s1)-phvar%yfr(q1)*&
              (dpair(pair1,s1)/pair(pair1)+dpair(pair2,s1)/pair(pair2)+&
              dpair(pair3,s1)/pair(pair3)+dpair(pair4,s1)/pair(pair4)-&
              dceqf1(ee,s1)/ceqf1(ee)-dceqf1(ff,s1)/ceqf1(ff)-&
              dceqf2(gg,s1)/ceqf2(gg)-dceqf2(hh,s1)/ceqf2(hh))
! Skipping this means I ignore effect of variable fracrion on pair and ceqf
!         dsquad(s1)=dsquad(s1)-phvar%yfr(q1)*&
!              (dpair(pair1,s1)/pair(pair1)+dpair(pair2,s1)/pair(pair2)+&
!              dpair(pair3,s1)/pair(pair3)+dpair(pair4,s1)/pair(pair4)-&
!              dceqf1(ee,s1)/ceqf1(ee)-dceqf1(ff,s1)/ceqf1(ff)-&
!              dceqf2(gg,s1)/ceqf2(gg)-dceqf2(hh,s1)/ceqf2(hh))
! skip 2nd derivatives
!         write(*,440)'3X lsub: ',s1,(lsub(s2),s2=1,ncon)
      enddo
!      write(*,440)'3X SQUAD: ',q1,squad,(dsquad(s1),s1=1,ncon)
   enddo quadloop
!
!   write(*,600)'3X SQUAD: ',squad,(dsquad(s1),s1=1,ncon)
! first derivatives are wrong ....
!   dsquad=zero
!   write(*,*)'3X done quad derivatives'
!   goto 900
!
!***********************************************************************
! we have multiplied with amounts above, (?) set invnorm=one
!   write(*,*)'3X second derivatives are approximate.  Atoms/FU: ',invnorm
! Values should be per formula unit!
   invnorm=one
! store results in appropriate places, values divided by RT
! This is G/RT
   phvar%gval(1,1)=phvar%gval(1,1)+invnorm*(ssub+send+squad)
! derivative of G wrt T, i.e. -S/R
   phvar%gval(2,1)=phvar%gval(2,1)+invnorm*(ssub+send+squad)/tval
   if(moded.gt.1) then
! Claude 2026.10.15 exact second derivatives of all entropy terms
! ln(y_q) term: 1/y_q on the diagonal
      h2q(1:ncon,1:ncon)=zero
      do s1=1,ncon
         dummy1=phvar%yfr(s1)
         if(dummy1.lt.1.0D-12) dummy1=1.0D-12
         h2q(s1,s1)=one/dummy1
      enddo
! ln(yy1) = ln(A) - ln(B), A=sum b1iA(k,q)*y_q, B=sum1AB
      do s1=1,nspin(1)
         if(yy1(s1).le.zero) cycle
         uu(1:ncon)=b1iA(s1,1:ncon)/(yy1(s1)*sum1AB)
         ww(1:ncon)=b1iAB(1:ncon)/sum1AB
         call mqmqa_addhess(ncon,fq,cy1(s1,1:ncon),phvar%yfr,uu,ww,.TRUE.,h2q)
      enddo
      do s1=1,nspin(2)
         if(yy2(s1).le.zero) cycle
         uu(1:ncon)=b2iX(s1,1:ncon)/(yy2(s1)*sum2XY)
         ww(1:ncon)=b2iXY(1:ncon)/sum2XY
         call mqmqa_addhess(ncon,fq,cy2(s1,1:ncon),phvar%yfr,uu,ww,.TRUE.,h2q)
      enddo
! pair and charge equivalent fractions are linear in the quad fractions
      do s1=1,noofpair
         if(pair(s1).le.zero) cycle
         uu(1:ncon)=dpair(s1,1:ncon)/pair(s1)
         call mqmqa_addhess(ncon,fq,cpr(s1,1:ncon),phvar%yfr,uu,ww,.FALSE.,h2q)
      enddo
      do s1=1,nspin(1)
         if(ceqf1(s1).le.zero) cycle
         uu(1:ncon)=dceqf1(s1,1:ncon)/ceqf1(s1)
         call mqmqa_addhess(ncon,fq,cc1(s1,1:ncon),phvar%yfr,uu,ww,.FALSE.,h2q)
      enddo
      do s1=1,nspin(2)
         if(ceqf2(s1).le.zero) cycle
         uu(1:ncon)=dceqf2(s1,1:ncon)/ceqf2(s1)
         call mqmqa_addhess(ncon,fq,cc2(s1,1:ncon),phvar%yfr,uu,ww,.FALSE.,h2q)
      enddo
      do s1=1,ncon
         do s2=s1,ncon
            phvar%d2gval(ixsym(s1,s2),1)=invnorm*h2q(s1,s2)
         enddo
      enddo
   endif
   if(moded.gt.0) then
! This is if first derivatives are requested (must be exact)
!      write(*,*)'3X start quad loop'
      do s1=1,ncon
         phvar%dgval(1,s1,1)=phvar%dgval(1,s1,1)+&
              invnorm*(dssub(s1)+dsend(s1)+dsquad(s1))
         phvar%dgval(2,s1,1)=phvar%dgval(2,s1,1)+&
              invnorm*(dssub(s1)+dsend(s1)+dsquad(s1))/tval
! second derivatives now calculated above (Claude 2026.10.15)
      enddo
!      write(*,*)'3X done quad loop'
!      write(*,431)'3X dS/Rq  :',(phvar%dgval(1,s1,1),s1=1,ncon)
!      write(*,431)'3X d2S/Rq2:',(phvar%d2gval(s1,1),s1=1,all2)
   endif
!   mqf=>phvar%mqmqaf ??
!   write(*,*)'3X pair do loop npair: ',phvar%mqmqaf%npair
!   write(*,*)'3X pair do loop mqf%pair: ',allocated(phvar%mqmqaf%pair)
!   write(*,'(a,3(1pe14.6))')'3X MQMQA:',phvar%gval(1,1),&
!        phvar%gval(1,1)*8.31451,phvar%gval(1,1)*8.31451*phvar%amfu
! replace pair by cpair to handle endmembers
! Creates problems calculating the entropy in this routine ... SUCK
!   write(*,*)'3X pair do loop mqf%dpair: ',allocated(phvar%mqmqaf%dpair)
   do s1=1,phvar%mqmqaf%npair
      phvar%mqmqaf%pair(s1)=cpair(s1)
      do s2=1,ncon
         phvar%mqmqaf%dpair(s1,s2)=dcpair(s1,s2)
! converge problems, maybe use dp?
!         mqf%dpair(s1,s2)=dp(s1,s2)
      enddo
   enddo
! 2026-05-11 diag: compact summary of entropy components and gradients
   if(ddebug) then
      write(*,'(a,9(1pe12.4))')'3XD y    :',(phvar%yfr(s1),s1=1,ncon)
      write(*,'(a,9(1pe12.4))')'3XD ssub :',ssub,(dssub(s1),s1=1,ncon)
      write(*,'(a,9(1pe12.4))')'3XD send :',send,(dsend(s1),s1=1,ncon)
      write(*,'(a,9(1pe12.4))')'3XD squad:',squad,(dsquad(s1),s1=1,ncon)
      write(*,'(a,9(1pe12.4))')'3XD chain:',zero,(dchain(s1),s1=1,ncon)
      write(*,'(a,9(1pe12.4))')'3XD total:',ssub+send+squad,&
           (dssub(s1)+dsend(s1)+dsquad(s1),s1=1,ncon)
      write(*,'(a,9(1pe12.4))')'3XD pair :',(pair(s1),s1=1,noofpair)
      write(*,'(a,9(1pe12.4))')'3XD ceqf1:',(ceqf1(s1),s1=1,nspin(1))
      write(*,'(a,9(1pe12.4))')'3XD ceqf2:',(ceqf2(s1),s1=1,nspin(2))
   endif
   if(ddebug) write(*,*)'3X Done MQMQA configurational entropy'
! TEST temporary fix
!   do s1=1,mqf%npair
!      write(*,'(a,F9.6,2x,10F10.6)')'3X cpair: ',mqf%pair(s1),&
!           (mqf%dpair(s1,s2),s2=1,mqf%nquad)
!   enddo
!
1000 continue
   return
 end subroutine config_entropy_mqmqa1

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine config_entropy_mqmqa2
!\begin{verbatim}
 subroutine config_entropy_mqmqa2(phvar,moded,lokph,tval)
! Claude 2026.11.06: MQMQA configurational entropy for any number of
! cations and anions, used when there are 2 or more anions.  The old
! routine config_entropy_mqmqa1 is kept unchanged for a single anion.
! The model is FactSage SUBQ as in Thermochimica   ... using x_
! (CompExcessGibbsEnergySUBG.f90).  For each quad q = AB/XY the
! contribution to G/RT per mole of quads, mu_q, is
!   sum_s (1/Z^s_q) ln X_s                          s = A,B,X,Y sites
! + sum_ik (m_iq*m_kq/zeta_ik) ln( X*_ik/(F_i F_k) )   pairs i/k in q
! + ln( X_q / ( W_q (X_AX X_AY X_BX X_BY)^0.75 / (Y_A Y_B Y_X Y_Y)^0.5 ))
! X_s site fractions, X*_ik zeta-weighted pair fractions, F_i=sum_k X*_ik,
! X_ik pair fractions, Y_s equivalent fractions, m_iq = 1 or 2 is the number
! of i in q and W_q=1, 2 or 4 (2 for each sublattice with 2 constituents).
! Every logarithm is of a ratio of sums L_k = sum_q a(k,q) y_q, i.e.
!   mu_q = sum_k c(q,k) ln L_k - ln W_q
! and for these sums G = sum_q y_q mu_q, dG/dy_q = mu_q and
! d2G/dy_q dy_r = sum_k c(q,k) a(k,r)/L_k exactly.  As in the old routine
! the fractions X_q are y_q, not y_q/sum(y), i.e. S*ln(S), S=sum_q y_q,
! is added to G (zero at S=1, adds 1 to dG/dy and 1/S to d2G/dy2).
! Values are G/RT for one formula unit stored as in config_entropy_mqmqa1.
!
! Claude 2026.11.28: GENERAL EXPLANATION (added on Bo's request)
! Called from calcg_internal (gtp3X) instead of config_entropy_mqmqa1 when
! the MQMQA phase has 2 or more anions (mqmqa_data%nan>=2), when there are
! more than 99 quads (the old routine has fixed array sizes) or when the
! logical mqmqa_entropy2 is set (for testing).
! Arguments: phvar is the phase_varres record of the composition set, the
! quad fractions are in phvar%yfr.  moded=0 only G, 1 also first
! derivatives, 2 also second derivatives.  tval is T, used for G.T.
! The result is ADDED to phvar%gval, %dgval and %d2gval (G/RT per formula
! unit).  In listings a quad AB/XY is written x_ABxy (cations uppercase,
! anions lowercase), here capital X, Y are used for the anions.
!
! The idea: all fractions in the SUBQ entropy (site fractions, pair
! fractions, equivalent fractions ...) are a ratio of two sums which are
! LINEAR in the quad fractions.  So every logarithm in the entropy can be
! written as a sum of ln(L_k) where each L_k = sum_q a(k,q)*y_q.
! This routine therefore works in 3 steps:
!  1. Set up two constant matrices (they depend only on the quads):
!     aa(k,q): coefficient of quad q in the linear sum L_k
!     cc(q,k): how many times ln(L_k) appears in mu_q (can be negative)
!     The sums L_k are grouped in blocks, the index kNc, kNct etc. below is
!     the position before each block:
!       kNc+i   N_i, amount of cation sites i       kNct  sum of all N_i
!       kNa+x   N_x, amount of anion sites x        kNat  sum of all N_x
!       kS+p    n*_p, zeta weighted pair amount     kSt   sum of all n*_p
!       kSi+i   sum of n*_ik over anions k for cation i
!       kSx+x   sum of n*_kx over cations k for anion x
!       kP+p    n_p, pair amount                   kPt   sum of all n_p
!       kYc+i   numerator of Y_i (cation equivalent fraction)
!       kYa+x   numerator of Y_x (anion equivalent fraction)
!       kSum    sum of all y_q (denominator of Y and of X_q)
!       kQ+q    y_q itself (the term ln(X_q))
!     Example: the site fraction X_i = N_i/sum(N) gives ln X_i =
!     ln(L_kNc+i) - ln(L_kNct), i.e. cc(q,kNc+i)=+1/Z and cc(q,kNct)=-1/Z.
!     The pair index p of a cation i and an anion x is pidx(i,x).
!  2. Calculate all L_k=sum a(k,q)*y_q and ln(L_k), then
!     mu_q = sum_k cc(q,k)*ln(L_k) - ln(W_q),   G = sum_q y_q*mu_q.
!     G is homogeneous of degree 1 in y, therefore dG/dy_q = mu_q and the
!     second derivatives are simply sum_k cc(q,k)*aa(k,r)/L_k.
!     The S*ln(S) term (S=sum y_q) is added as in config_entropy_mqmqa1.
!  3. Store the site fractions (yy1, yy2), equivalent fractions (ceqf1,
!     ceqf2) and pair fractions (pair) with derivatives in phvar%mqmqaf,
!     they are needed by the excess routine mqmqa_excess2 and listings.
! With 1 anion this routine gives the same result as config_entropy_mqmqa1
! (tested 2026.11.06), it is then used only for more than 99 quads.
! Note that all matrices are set up at each call, they could be saved
! between calls as they depend only on the quads.
   implicit none
   type(gtp_phase_varres), pointer :: phvar
   integer moded,lokph
   double precision tval
!\end{verbatim}
   integer ncon,nc,na,np,q,r,s,k,i,x,p,ii,jj
   integer kNc,kNct,kNa,kNat,kS,kSi,kSx,kSt,kP,kPt,kYc,kYa,kSum,kQ
   integer cat(2),an(2),ncq,naq,nterms
   double precision zz(4),zc(2),za(2),w,ss,gg
   double precision, allocatable :: aa(:,:),cc(:,:),ll(:),lnl(:),cw(:)
   double precision, allocatable :: mu(:),h2(:,:)
   integer, allocatable :: pidx(:,:)
   double precision, parameter :: lmin=1.0D-300
!
   ncon=phlista(lokph)%tnooffr
   nc=mqmqa_data%ncon1
   na=mqmqa_data%ncon2
   np=mqmqa_data%npair
! index of the first-1 position of each kind of sum L_k
   kNc=0                ! N_i cation sites, i=1..nc
   kNct=kNc+nc+1        ! sum of N_i
   kNa=kNct             ! N_x anion sites, x=1..na
   kNat=kNa+na+1        ! sum of N_x
   kS=kNat              ! n*_ik, p=1..np
   kSi=kS+np            ! n*_i. = sum_k n*_ik
   kSx=kSi+nc           ! n*_.k
   kSt=kSx+na+1         ! N* = sum n*_ik
   kP=kSt               ! n_ik pair amounts
   kPt=kP+np+1          ! sum n_ik
   kYc=kPt              ! Y_i numerator, cations
   kYa=kYc+nc           ! Y_x numerator, anions
   kSum=kYa+na+1        ! sum of y_q
   kQ=kSum              ! y_q itself
   nterms=kQ+ncon
   allocate(aa(nterms,ncon),cc(ncon,nterms),ll(nterms),lnl(nterms))
   allocate(cw(ncon),mu(ncon),h2(ncon,ncon),pidx(nc,na))
   aa=zero; cc=zero; cw=zero
! STEP 1: the matrices aa and cc
! pair index of cation i and anion x.  A pair A/X is stored as a quad AA/XX
! with contyp(5,q)>0 equal to the pair number, contyp(11) is the cation and
! -contyp(12) the anion (anions are negative in contyp)
   pidx=0
   do q=1,ncon
      p=mqmqa_data%contyp(5,q)
      if(p.gt.0) then
         i=mqmqa_data%contyp(11,q)
         x=-mqmqa_data%contyp(12,q)
         if(i.lt.1 .or. i.gt.nc .or. x.lt.1 .or. x.gt.na) then
            write(*,*)'3XQ entropy2: wrong pair indices',q,i,x
            gx%bmperr=4399; goto 1000
         endif
         pidx(i,x)=p
      endif
   enddo
!------------------------------------------------------------
! the coefficients a(k,q) of the sums and c(q,k) of the logarithms
   quads: do q=1,ncon
      zz=mqmqa_data%constoi(1:4,q)
      cat=0; an=0; ncq=0; naq=0
      if(mqmqa_data%contyp(5,q).gt.0) then
! a pair A/X, i.e. AA/XX, Z^A and Z^X in constoi(1..2)
         ncq=1; naq=1
         cat(1)=mqmqa_data%contyp(11,q); zc(1)=zz(1)
         an(1)=-mqmqa_data%contyp(12,q); za(1)=zz(2)
      else
! cations (positive) followed by anions (negative) in contyp(11..14)
         do s=1,4
            jj=mqmqa_data%contyp(10+s,q)
            if(jj.gt.0) then
               ncq=ncq+1; cat(ncq)=jj; zc(ncq)=zz(s)
            elseif(jj.lt.0) then
               naq=naq+1; an(naq)=-jj; za(naq)=zz(s)
            endif
         enddo
      endif
      if(ncq.lt.1 .or. naq.lt.1) then
         write(*,*)'3XQ entropy2: quad without cation or anion',q
         gx%bmperr=4399; goto 1000
      endif
! cw(q) is W_q: 1 for A2/X2, 2 for AB/X2 or A2/XY, 4 for AB/XY. If a
! sublattice has a single constituent it is put in both positions so the
! loops below always go over 2 cation and 2 anion positions
      cw(q)=one
      if(ncq.eq.1) then
         cat(2)=cat(1); zc(2)=zc(1)
      else
         cw(q)=2.0D0*cw(q)
      endif
      if(naq.eq.1) then
         an(2)=an(1); za(2)=za(1)
      else
         cw(q)=2.0D0*cw(q)
      endif
! site amounts, both sites of each sublattice (same species twice if alone)
! a quad contributes 1/Z to the amount of each of its 4 sites, the entropy
! term is (1/Z) ln(N_i/sum N) giving +1/Z for N_i and -1/Z for sum N
      do s=1,2
         i=cat(s)
         aa(kNc+i,q)=aa(kNc+i,q)+one/zc(s)
         aa(kNct,q)=aa(kNct,q)+one/zc(s)
         cc(q,kNc+i)=cc(q,kNc+i)+one/zc(s)
         cc(q,kNct)=cc(q,kNct)-one/zc(s)
         x=an(s)
         aa(kNa+x,q)=aa(kNa+x,q)+one/za(s)
         aa(kNat,q)=aa(kNat,q)+one/za(s)
         cc(q,kNa+x)=cc(q,kNa+x)+one/za(s)
         cc(q,kNat)=cc(q,kNat)-one/za(s)
! equivalent fractions Y, numerators m/2, the denominator is sum y_q
         aa(kYc+i,q)=aa(kYc+i,q)+0.5D0
         aa(kYa+x,q)=aa(kYa+x,q)+0.5D0
         cc(q,kYc+i)=cc(q,kYc+i)+0.5D0
         cc(q,kYa+x)=cc(q,kYa+x)+0.5D0
         cc(q,kSum)=cc(q,kSum)-one
      enddo
! the pairs in the quad, each of the 4 combinations of the sites
! the pair amounts n_ik give the -0.75*ln(X_ik) in the last SUBQ term and
! the zeta weighted n*_ik give the term ln(X*_ik/(F_i F_k)), F_i=sum_k X*_ik
      do ii=1,2
         do jj=1,2
            i=cat(ii); x=an(jj)
            p=pidx(i,x)
            if(p.le.0) then
               write(*,*)'3XQ entropy2: missing pair for quad',q,i,x
               gx%bmperr=4399; goto 1000
            endif
! pair amounts n_ik, each combination adds 1, together m_i*m_k
            aa(kP+p,q)=aa(kP+p,q)+one
            aa(kPt,q)=aa(kPt,q)+one
            cc(q,kP+p)=cc(q,kP+p)-0.75D0
            cc(q,kPt)=cc(q,kPt)+0.75D0
! zeta weighted pair amounts n*_ik
            w=one/mqmqa_data%qfnnsnn(p)
            aa(kS+p,q)=aa(kS+p,q)+w
            aa(kSi+i,q)=aa(kSi+i,q)+w
            aa(kSx+x,q)=aa(kSx+x,q)+w
            aa(kSt,q)=aa(kSt,q)+w
            cc(q,kS+p)=cc(q,kS+p)+w
            cc(q,kSt)=cc(q,kSt)+w
            cc(q,kSi+i)=cc(q,kSi+i)-w
            cc(q,kSx+x)=cc(q,kSx+x)-w
         enddo
      enddo
! the quad itself
      aa(kQ+q,q)=one
      aa(kSum,q)=one
      cc(q,kQ+q)=cc(q,kQ+q)+one
      cc(q,kSum)=cc(q,kSum)-one
   enddo quads
!------------------------------------------------------------
! STEP 2: the sums, their logarithms and mu_q
! lmin avoids ln(0) for a sum which is zero (a species with zero fraction)
   do k=1,nterms
      ss=zero
      do q=1,ncon
         ss=ss+aa(k,q)*phvar%yfr(q)
      enddo
      ll(k)=max(ss,lmin)
      lnl(k)=log(ll(k))
   enddo
   ss=ll(kSum)
   gg=zero
   do q=1,ncon
      mu(q)=-log(cw(q))
      do k=1,nterms
         if(cc(q,k).ne.zero) mu(q)=mu(q)+cc(q,k)*lnl(k)
      enddo
      gg=gg+phvar%yfr(q)*mu(q)
   enddo
! add S*ln(S), X_q=y_q as in the old routine
   gg=gg+ss*log(ss)
   phvar%gval(1,1)=phvar%gval(1,1)+gg
   phvar%gval(2,1)=phvar%gval(2,1)+gg/tval
   if(moded.gt.0) then
      do q=1,ncon
         w=mu(q)+log(ss)+one
         phvar%dgval(1,q,1)=phvar%dgval(1,q,1)+w
         phvar%dgval(2,q,1)=phvar%dgval(2,q,1)+w/tval
      enddo
   endif
   if(moded.gt.1) then
! second derivatives: d mu_q/dy_r = sum_k cc(q,k)*aa(k,r)/L_k. This is
! symmetric in theory, the average of h2(q,r) and h2(r,q) removes rounding
! errors.  1/S comes from the S*ln(S) term
      h2=zero
      do q=1,ncon
         do k=1,nterms
            if(cc(q,k).eq.zero) cycle
            w=cc(q,k)/ll(k)
            do r=1,ncon
               if(aa(k,r).ne.zero) h2(q,r)=h2(q,r)+w*aa(k,r)
            enddo
         enddo
      enddo
      do q=1,ncon
         do r=q,ncon
            phvar%d2gval(ixsym(q,r),1)=0.5D0*(h2(q,r)+h2(r,q))+one/ss
         enddo
      enddo
   endif
!------------------------------------------------------------
! STEP 3: fractions needed by excess parameters and listings, as
! config_entropy_mqmqa1.
! yy1, yy2 site fractions, ceqf1, ceqf2 equivalent fractions, pair fractions
! They are ratios of the sums L_k, the derivative of a ratio u/v with
! respect to y_q is (a(u,q)-(u/v)*a(v,q))/v.  The second derivatives d2yy1,
! d2yy2 are set to zero and not calculated.
   if(.not.allocated(phvar%mqmqaf%yy1)) then
      phvar%mqmqaf%nquad=ncon; phvar%mqmqaf%npair=np
      phvar%mqmqaf%ns1=nc; phvar%mqmqaf%ns2=na
      allocate(phvar%mqmqaf%yy1(nc),phvar%mqmqaf%yy2(na))
      allocate(phvar%mqmqaf%dyy1(nc,ncon),phvar%mqmqaf%dyy2(na,ncon))
      allocate(phvar%mqmqaf%d2yy1(nc,ncon*(ncon+1)/2))
      allocate(phvar%mqmqaf%d2yy2(na,ncon*(ncon+1)/2))
      allocate(phvar%mqmqaf%ceqf1(nc),phvar%mqmqaf%ceqf2(na))
      allocate(phvar%mqmqaf%dceqf1(nc,ncon),phvar%mqmqaf%dceqf2(na,ncon))
      allocate(phvar%mqmqaf%pair(np),phvar%mqmqaf%dpair(np,ncon))
      phvar%mqmqaf%d2yy1=zero; phvar%mqmqaf%d2yy2=zero
   endif
   do i=1,nc
      phvar%mqmqaf%yy1(i)=ll(kNc+i)/ll(kNct)
      phvar%mqmqaf%ceqf1(i)=ll(kYc+i)/ss
      do q=1,ncon
         phvar%mqmqaf%dyy1(i,q)=(aa(kNc+i,q)-&
              phvar%mqmqaf%yy1(i)*aa(kNct,q))/ll(kNct)
         phvar%mqmqaf%dceqf1(i,q)=(aa(kYc+i,q)-phvar%mqmqaf%ceqf1(i))/ss
      enddo
   enddo
   do x=1,na
      phvar%mqmqaf%yy2(x)=ll(kNa+x)/ll(kNat)
      phvar%mqmqaf%ceqf2(x)=ll(kYa+x)/ss
      do q=1,ncon
         phvar%mqmqaf%dyy2(x,q)=(aa(kNa+x,q)-&
              phvar%mqmqaf%yy2(x)*aa(kNat,q))/ll(kNat)
         phvar%mqmqaf%dceqf2(x,q)=(aa(kYa+x,q)-phvar%mqmqaf%ceqf2(x))/ss
      enddo
   enddo
   do p=1,np
      phvar%mqmqaf%pair(p)=ll(kP+p)/ll(kPt)
      do q=1,ncon
         phvar%mqmqaf%dpair(p,q)=(aa(kP+p,q)-&
              phvar%mqmqaf%pair(p)*aa(kPt,q))/ll(kPt)
      enddo
   enddo
1000 continue
   return
 end subroutine config_entropy_mqmqa2

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine mqmqa_groups2
!\begin{verbatim}
 subroutine mqmqa_groups2(line)
! Claude 2026.11.06: chemical groups and exceptions for MQMQA with several
! anions, same TDB syntax as set_tdbgroups:
!     GROUPS NA K LI ; MG CA ; ... ; / CL I ;
!     EXCEPTIONS MG;NA,K/CL NA,MG,U2/CL ... !
! line is the text after GROUPS.  The result is stored in mqmqa_data%catgroup,
! %angroup, %excat and %nexc and used by mqmqa_excess2.  The rule is the same
! as in Thermochimica: for a binary A-B with A and B in different groups a
! third cation in the group of A (or B) is asymmetric (Toop) with A (or B),
! otherwise symmetric (Kohler).  The same for anions.  X;A,B (or X:A,B) means
! X is the Toop cation in X-A-B, A,B,C symmetric.  /anion means only for that
! anion, without anion for all anions.
   implicit none
   character line*(*)
!\end{verbatim}
   integer nc,na,ip,ngrp,kk,k1,k2,ic,ia,toop,jc,ignored,ian
   character token*80,cname(3)*24
   logical exceptions,anions,lastsemi
   integer cats(3)
!
   nc=mqmqa_data%ncon1
   na=mqmqa_data%ncon2
   if(allocated(mqmqa_data%catgroup)) deallocate(mqmqa_data%catgroup)
   if(allocated(mqmqa_data%angroup)) deallocate(mqmqa_data%angroup)
   if(allocated(mqmqa_data%excat)) deallocate(mqmqa_data%excat)
   allocate(mqmqa_data%catgroup(nc),mqmqa_data%angroup(na))
   allocate(mqmqa_data%excat(5,100))
   mqmqa_data%catgroup=0; mqmqa_data%angroup=0; mqmqa_data%excat=0
   mqmqa_data%nexc=0
   ngrp=1; ignored=0
   exceptions=.FALSE.; anions=.FALSE.; lastsemi=.FALSE.
   ip=1
   groups: do while(next_token2(line,ip,token,.TRUE.))
      if(token.eq.'EXCEPTIONS') then
         exceptions=.TRUE.
         exit groups
      elseif(token(1:1).eq.'/') then
         if(lastsemi) ngrp=ngrp-1
         anions=.TRUE.
         if(len_trim(token).gt.1) then
! the first anion directly after /
            ia=anion_index(token(2:))
            if(ia.gt.0) mqmqa_data%angroup(ia)=ngrp
         endif
      elseif(token.eq.';') then
         ngrp=ngrp+1
         lastsemi=.TRUE.
         cycle groups
      elseif(anions) then
         ia=anion_index(token)
         if(ia.gt.0) then
            mqmqa_data%angroup(ia)=ngrp
         else
            ignored=ignored+1
         endif
      else
         ic=cation_index(token)
         if(ic.gt.0) then
            if(mqmqa_data%catgroup(ic).ne.0) then
               write(kou,100)trim(token)
100            format('3XQ Cation ',a,' in more than one group, ignored')
            else
               mqmqa_data%catgroup(ic)=ngrp
            endif
         else
            ignored=ignored+1
         endif
      endif
      lastsemi=.FALSE.
   enddo groups
! a constituent in no group is in a group of its own
   do ic=1,nc
      if(mqmqa_data%catgroup(ic).eq.0) then
         ngrp=ngrp+1; mqmqa_data%catgroup(ic)=ngrp
      endif
   enddo
   do ia=1,na
      if(mqmqa_data%angroup(ia).eq.0) then
         ngrp=ngrp+1; mqmqa_data%angroup(ia)=ngrp
      endif
   enddo
!------------ exceptions
   if(exceptions) then
      except: do while(next_token2(line,ip,token,.FALSE.))
         ian=0
         kk=index(token,'/')
         if(kk.gt.0) then
            ian=anion_index(token(kk+1:))
            if(ian.eq.0) then
               ignored=ignored+1
               cycle except
            endif
            token(kk:)=' '
         endif
         toop=0
         kk=index(token,':')
         if(kk.eq.0) kk=index(token,';')
         if(kk.gt.0) then
            toop=1
            token(kk:kk)=','
         endif
         k1=index(token,',')
         k2=index(token(k1+1:),',')+k1
         if(k1.le.1 .or. k2.le.k1+1 .or. k2.ge.len_trim(token) .or. &
              index(token(k2+1:),',').gt.0) then
            write(kou,200)trim(token)
200         format('3XQ Illegal ternary exception ignored: ',a)
            cycle except
         endif
         cname(1)=token(1:k1-1)
         cname(2)=token(k1+1:k2-1)
         cname(3)=token(k2+1:)
         do jc=1,3
            cats(jc)=cation_index(cname(jc))
            if(cats(jc).eq.0) then
               ignored=ignored+1
               cycle except
            endif
         enddo
         if(mqmqa_data%nexc.ge.size(mqmqa_data%excat,2)) then
            write(kou,*)'3XQ Too many ternary exceptions, rest ignored'
            exit except
         endif
         mqmqa_data%nexc=mqmqa_data%nexc+1
         mqmqa_data%excat(1:3,mqmqa_data%nexc)=cats
         if(toop.gt.0) mqmqa_data%excat(4,mqmqa_data%nexc)=cats(1)
         mqmqa_data%excat(5,mqmqa_data%nexc)=ian
      enddo except
   endif
   write(kou,310)ngrp,mqmqa_data%nexc
310 format('3XQ Chemical groups: ',i3,', exceptions: ',i3,&
         ' (MQMQA with several anions)')
   return
 contains
!
   logical function next_token2(text,jp,tok,semi)
! next token separated by spaces, if semi is TRUE ; is a token by itself
! FALSE at the end of text or at !
   character text*(*),tok*(*)
   integer jp,jq
   logical semi
   tok=' '
   next_token2=.FALSE.
   do while(jp.le.len_trim(text))
      if(text(jp:jp).ne.' ') exit
      jp=jp+1
   enddo
   if(jp.gt.len_trim(text)) return
   if(text(jp:jp).eq.'!') return
   if(semi .and. text(jp:jp).eq.';') then
      tok=';'
      jp=jp+1
   else
      jq=jp
      do while(jq.le.len_trim(text))
         if(text(jq:jq).eq.' ' .or. text(jq:jq).eq.'!' .or. &
              (semi .and. text(jq:jq).eq.';')) exit
         jq=jq+1
      enddo
      tok=text(jp:jq-1)
      jp=jq
   endif
   next_token2=.TRUE.
   end function next_token2
!
   integer function cation_index(cat)
! sublattice index of a cation from its species name, 0 if not a cation
   character cat*(*)
   integer jj
   cation_index=0
   do jj=1,size(mqmqa_data%cat2species)
      if(splista(mqmqa_data%cat2species(jj))%symbol.eq.cat) then
         cation_index=jj
         return
      endif
   enddo
   end function cation_index
!
   integer function anion_index(an)
! sublattice index of an anion from its species name, 0 if not an anion
   character an*(*)
   integer jj
   anion_index=0
   do jj=1,size(mqmqa_data%an2species)
      if(mqmqa_data%an2species(jj).le.0) cycle
      if(splista(mqmqa_data%an2species(jj))%symbol.eq.an) then
         anion_index=jj
         return
      endif
   enddo
   end function anion_index
 end subroutine mqmqa_groups2

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine mqmqa_excess2
!\begin{verbatim}
 subroutine mqmqa_excess2(lokph,phres,ceq,moded)
! Claude 2026.11.06: MQMQA excess parameters when there are several anions,
! the FactSage SUBQ formulation as in Thermochimica
! (CompExcessGibbsEnergySUBG.f90).  A binary parameter has 3 quads, a block
! quad AB/XX (cation binary A-B with anion X) or AA/XY (anion binary X-Y with
! cation A) and the two pairs A/X, B/X or A/X, A/Y.  The p power belongs to
! the pair with the lowest constituent index (A or X), q to the other one.
!  G type: L * chi_1^p * chi_2^q
!  Q type: L * xi_1^p * xi_2^q / (xi_1+xi_2)^(p+q)
! The chi are fractions of quads, in a cation binary A-B with anion X
!  chi_1 = sum(quads i,j/k,l with i,j in S1, weight) / sum(i,j in S1 or S2)
! with weight 1 if k=l=X, 0.5 if one of k,l is X, otherwise 0.  S1 has A and
! the cations asymmetric with A (Toop), S2 has B and those asymmetric with B.
! The xi are sums of the pair fractions i/X for i in S1 or S2 (/4).
! Anion binaries the same with cations and anions exchanged.
! The parameter is multiplied with y_block + sum of y_q for quads AB/XZ
! (cation binary) or AC/XY (anion binary) times Z^X_block/(2*Z^X_q) or
! Z^A_block/(2*Z^A_q).  The TDB values are half of the DAT values.
! Each term is L * product_m (a_m . y)^e_m with linear a_m, so the first and
! second derivatives are exact:
!   dF/dy_r = F sum_m e_m a_mr/L_m
!   d2F/dy_r dy_s = F (g_r g_s - sum_m e_m a_mr a_ms/L_m^2)
! Ternary (4 quads), B and R type parameters are not yet implemented.
   implicit none
   integer lokph,moded
   type(gtp_phase_varres), pointer :: phres
   type(gtp_equilibrium_data), pointer :: ceq
!\end{verbatim}
   type(gtp_endmember), pointer :: endmemrec
   type(gtp_interaction), pointer :: int1,int2,int3
   integer ncon,nc,na,q,cons(4)
   integer, allocatable :: qc(:,:),qa(:,:)
   double precision rtg
   logical, save :: warn1=.TRUE.,warn2=.TRUE.
!
   ncon=phlista(lokph)%tnooffr
   nc=mqmqa_data%ncon1
   na=mqmqa_data%ncon2
   rtg=globaldata%rgas*ceq%tpval(1)
! cations and anions of all quads
   allocate(qc(2,ncon),qa(2,ncon))
   do q=1,ncon
      call mqmqa_quad_cat_an(q,qc(1,q),qc(2,q),qa(1,q),qa(2,q))
   enddo
! loop through the parameter tree
   endmemrec=>phlista(lokph)%ordered
   do while(associated(endmemrec))
      cons(1)=endmemrec%fraclinks(1,1)
! the G parameter of an SNN quad, for AB/XX and AA/XY quads it is also added
! to the reciprocal quads AB/XZ and AC/XY like the excess parameters
      if(mqmqa_data%contyp(5,cons(1)).eq.0) then
         call endmemparam(cons(1))
         if(gx%bmperr.ne.0) goto 1000
      endif
      int1=>endmemrec%intpointer
      do while(associated(int1))
         cons(2)=int1%fraclink(1)
         call oneparam(int1,2)
         if(gx%bmperr.ne.0) goto 1000
         int2=>int1%highlink
         do while(associated(int2))
            cons(3)=int2%fraclink(1)
            call oneparam(int2,3)
            if(gx%bmperr.ne.0) goto 1000
            int3=>int2%highlink
            do while(associated(int3))
               cons(4)=int3%fraclink(1)
               call oneparam(int3,4)
               if(gx%bmperr.ne.0) goto 1000
               int3=>int3%nextlink
            enddo
            int2=>int2%nextlink
         enddo
         int1=>int1%nextlink
      enddo
      endmemrec=>endmemrec%nextem
   enddo
1000 continue
   return
 contains
!------------------------------------------------------------------
   subroutine oneparam(intrec,nq)
! all property records of interaction record intrec with nq quads in cons
! nq=3 binary, nq=4 ternary (block AB/XX, A/X, B/X and D/X)
   type(gtp_interaction), pointer :: intrec
   integer nq
   type(gtp_property), pointer :: proprec
   integer jj,blk,e1,e2,ed,ia,ib,id,ix,iy,ppow,qpow,rpow,i,j,k,l,s,r,nf,q
   integer lokfun,npair,pp(3)
   logical catbin,s1(max(nc,na)),s2(max(nc,na))
   double precision tpf(6),w
   double precision av(ncon,7),ex(7),xi1(ncon),xi2(ncon),yd(ncon),yo(ncon)
   proprec=>intrec%propointer
   props: do while(associated(proprec))
      if(proprec%proptype.lt.34 .or. proprec%proptype.gt.36) then
         proprec=>proprec%nextpr; cycle props
      endif
      if(proprec%proptype.eq.36) then
         if(warn1) write(kou,10)
10       format('3XQ Warning: B type MQMQA parameters not yet',&
              ' implemented for several anions, ignored')
         warn1=.FALSE.
         proprec=>proprec%nextpr; cycle props
      endif
! the block quad is the one which is not a pair
      blk=0; npair=0
      do jj=1,nq
         if(mqmqa_data%contyp(5,cons(jj)).eq.0) then
            if(blk.ne.0) blk=-1
            if(blk.eq.0) blk=cons(jj)
         else
            npair=npair+1; pp(npair)=cons(jj)
         endif
      enddo
      if(blk.le.0 .or. (nq.ne.3 .and. nq.ne.4)) goto 800
      catbin=qc(1,blk).ne.qc(2,blk)
      if(.not.catbin .and. nq.eq.4) goto 800
! e1 < e2 are the pairs of the binary, ed the third cation of a ternary
      e1=0; e2=0; ed=0
      do jj=1,npair
         if(catbin) then
            if(mqmqa_data%pair2an(mqmqa_data%contyp(5,pp(jj))).ne.qa(1,blk)) &
                 goto 800
            i=mqmqa_data%pair2cat(mqmqa_data%contyp(5,pp(jj)))
            if(i.ne.qc(1,blk) .and. i.ne.qc(2,blk)) then
               ed=pp(jj); cycle
            endif
         endif
         if(e1.eq.0) then
            e1=pp(jj)
         else
            e2=pp(jj)
         endif
      enddo
      if(e2.eq.0 .or. (nq.eq.4 .and. ed.eq.0)) goto 800
      if(catbin) then
         ia=mqmqa_data%pair2cat(mqmqa_data%contyp(5,e1))
         ib=mqmqa_data%pair2cat(mqmqa_data%contyp(5,e2))
         ix=qa(1,blk); iy=ix
      else
         ia=qc(1,blk); ib=ia
         ix=mqmqa_data%pair2an(mqmqa_data%contyp(5,e1))
         iy=mqmqa_data%pair2an(mqmqa_data%contyp(5,e2))
      endif
      id=0
      if(ed.gt.0) id=mqmqa_data%pair2cat(mqmqa_data%contyp(5,ed))
      call mqmqa_asymsets2(catbin,ia,ib,ix,iy,s1,s2)
      lokfun=proprec%degreelink(0)
      call eval_tpfun(lokfun,ceq%tpval,tpf,ceq%eq_tpres)
      if(gx%bmperr.ne.0) goto 900
      tpf=tpf/rtg
      ppow=proprec%asymdata%ppow
      qpow=proprec%asymdata%qpow
      rpow=proprec%asymdata%rpow
!--------- the linear factors, av(:,1) is the multiplier of the parameter
      av=zero; ex=zero
      call prefactor(blk,catbin,ia,ib,ix,iy,av(:,1))
      ex(1)=one
! xi1, xi2 sums of pair fractions i/X (i in S1 or S2) /4, yd for cation id,
! for an anion binary the pairs A/k with k in S1 or S2
      xi1=zero; xi2=zero; yd=zero; yo=zero
      do q=1,ncon
         do s=1,2
            do r=1,2
               if(catbin) then
                  if(qa(r,q).ne.ix) cycle
                  if(s1(qc(s,q))) xi1(q)=xi1(q)+0.25D0
                  if(s2(qc(s,q))) xi2(q)=xi2(q)+0.25D0
                  if(qc(s,q).eq.id) yd(q)=yd(q)+0.25D0
               else
                  if(qc(s,q).ne.ia) cycle
                  if(s1(qa(r,q))) xi1(q)=xi1(q)+0.25D0
                  if(s2(qa(r,q))) xi2(q)=xi2(q)+0.25D0
               endif
            enddo
         enddo
      enddo
      do q=1,ncon
         i=qc(1,q); j=qc(2,q); k=qa(1,q); l=qa(2,q)
         if(proprec%proptype.eq.34) then
! G type, chi fractions
            if(catbin) then
               w=zero
               if(k.eq.ix .and. l.eq.ix) then
                  w=one
               elseif(k.eq.ix .or. l.eq.ix) then
                  w=0.5D0
               endif
               if(s1(i) .and. s1(j)) av(q,2)=w
               if(s2(i) .and. s2(j)) av(q,3)=w
               if((s1(i).or.s2(i)) .and. (s1(j).or.s2(j))) av(q,4)=w
            else
               w=zero
               if(i.eq.ia .and. j.eq.ia) then
                  w=one
               elseif(i.eq.ia .or. j.eq.ia) then
                  w=0.5D0
               endif
               if(s1(k) .and. s1(l)) av(q,2)=w
               if(s2(k) .and. s2(l)) av(q,3)=w
               if((s1(k).or.s2(k)) .and. (s1(l).or.s2(l))) av(q,4)=w
            endif
         else
! Q type, xi fractions
            av(q,2)=xi1(q); av(q,3)=xi2(q); av(q,4)=xi1(q)+xi2(q)
         endif
      enddo
      ex(2)=dble(ppow); ex(3)=dble(qpow); ex(4)=-dble(ppow+qpow)
      nf=4
      if(nq.eq.4) then
! ternary factor as in Thermochimica, Y_d is yd
         av(:,5)=yd; ex(5)=one
         nf=7
         if(s2(id)) then
! (Y_d/xi2)*(1-Y_b/xi2)**(r-1)
            yo=zero
            call pairsum(ib,ix,yo)
            av(:,6)=xi2; ex(6)=-dble(rpow)
            av(:,7)=xi2-yo; ex(7)=dble(rpow-1)
         elseif(s1(id)) then
            yo=zero
            call pairsum(ia,ix,yo)
            av(:,6)=xi1; ex(6)=-dble(rpow)
            av(:,7)=xi1-yo; ex(7)=dble(rpow-1)
         else
! Y_d*(1-xi1-xi2)**(r-1), 1 written as sum of y
            ex(6)=zero
            av(:,7)=one-xi1-xi2; ex(7)=dble(rpow-1)
         endif
      endif
      call addterm(av,ex,nf,tpf)
      proprec=>proprec%nextpr
      cycle props
! unexpected combination of quads
800   continue
      if(warn2) write(kou,20)
20    format('3XQ Warning: MQMQA parameter with unexpected quads ignored')
      warn2=.FALSE.
      proprec=>proprec%nextpr
   enddo props
900 continue
   end subroutine oneparam
!------------------------------------------------------------------
   subroutine pairsum(ic,ix,yy)
! sum of pair fraction ic/ix /4 as linear coefficients of the quads
   integer ic,ix
   double precision yy(ncon)
   integer q,s,r
   do q=1,ncon
      do s=1,2
         do r=1,2
            if(qc(s,q).eq.ic .and. qa(r,q).eq.ix) yy(q)=yy(q)+0.25D0
         enddo
      enddo
   enddo
   end subroutine pairsum
!------------------------------------------------------------------
   subroutine endmemparam(blk)
! G parameter of the SNN quad blk (no composition dependence)
   integer blk
   type(gtp_property), pointer :: proprec
   integer ia,ib,ix,iy,lokfun
   logical catbin
   double precision tpf(6),av(ncon,1),ex(1)
   proprec=>endmemrec%propointer
   do while(associated(proprec))
      if(proprec%proptype.eq.1) then
         call eval_tpfun(proprec%degreelink(0),ceq%tpval,tpf,ceq%eq_tpres)
         if(gx%bmperr.ne.0) return
         tpf=tpf/rtg
         av=zero
         if(qc(1,blk).ne.qc(2,blk) .and. qa(1,blk).ne.qa(2,blk)) then
! a reciprocal quad AB/XY, only its own fraction
            av(blk,1)=one
         else
            catbin=qc(1,blk).ne.qc(2,blk)
            ia=qc(1,blk); ib=qc(2,blk); ix=qa(1,blk); iy=qa(2,blk)
            call prefactor(blk,catbin,ia,ib,ix,iy,av(:,1))
         endif
         ex(1)=one
         call addterm(av,ex,1,tpf)
      endif
      proprec=>proprec%nextpr
   enddo
   end subroutine endmemparam
!------------------------------------------------------------------
   subroutine prefactor(blk,catbin,ia,ib,ix,iy,pf)
! the multiplier of a binary parameter with block quad blk: y_blk plus
! y_q*Z_blk/(2*Z_q) for the quads AB/XZ (cation binary A-B with anion X) or
! AC/XY (anion binary X-Y with cation A), Z of X or A
   integer blk,ia,ib,ix,iy
   logical catbin
   double precision pf(ncon)
   integer q
   double precision zb
   pf(blk)=one
   if(catbin) then
      zb=zsite(blk,ix,.FALSE.)
   else
      zb=zsite(blk,ia,.TRUE.)
   endif
   do q=1,ncon
      if(q.eq.blk) cycle
      if(catbin) then
         if(qc(1,q).eq.min(ia,ib) .and. qc(2,q).eq.max(ia,ib) .and. &
              qa(1,q).ne.qa(2,q) .and. (qa(1,q).eq.ix .or. qa(2,q).eq.ix)) &
              pf(q)=zb/(2.0D0*zsite(q,ix,.FALSE.))
      else
         if(qa(1,q).eq.min(ix,iy) .and. qa(2,q).eq.max(ix,iy) .and. &
              qc(1,q).ne.qc(2,q) .and. (qc(1,q).eq.ia .or. qc(2,q).eq.ia)) &
              pf(q)=zb/(2.0D0*zsite(q,ia,.TRUE.))
      endif
   enddo
   end subroutine prefactor
!------------------------------------------------------------------
   double precision function zsite(iq,isp,cation)
! coordination number of cation (or anion) isp (sublattice index) in quad iq
   integer iq,isp
   logical cation
   integer jj,kk
   zsite=one
   if(mqmqa_data%contyp(5,iq).gt.0) then
      if(cation) then
         zsite=mqmqa_data%constoi(1,iq)
      else
         zsite=mqmqa_data%constoi(2,iq)
      endif
      return
   endif
   do jj=1,4
      kk=mqmqa_data%contyp(10+jj,iq)
      if((cation .and. kk.eq.isp) .or. (.not.cation .and. kk.eq.-isp)) then
         zsite=mqmqa_data%constoi(jj,iq)
         return
      endif
   enddo
   end function zsite
!------------------------------------------------------------------
   subroutine addterm(av,ex,nf,tpf)
! add tpf * product_m (av(:,m).y)^ex(m) and its derivatives to phres
   integer nf
   double precision av(ncon,nf),ex(nf),tpf(6)
   double precision lm(nf),ff,gr(ncon),w2
   integer m,r,s,itp
   double precision, parameter :: lmin=1.0D-200
   ff=one
   do m=1,nf
      lm(m)=zero
      if(ex(m).eq.zero) cycle
      do r=1,ncon
         lm(m)=lm(m)+av(r,m)*phres%yfr(r)
      enddo
      lm(m)=max(lm(m),lmin)
      ff=ff*lm(m)**ex(m)
   enddo
   gr=zero
   do r=1,ncon
      do m=1,nf
         if(ex(m).ne.zero .and. av(r,m).ne.zero) &
              gr(r)=gr(r)+ex(m)*av(r,m)/lm(m)
      enddo
   enddo
   do itp=1,6
      phres%gval(itp,1)=phres%gval(itp,1)+tpf(itp)*ff
   enddo
   if(moded.gt.0) then
      do r=1,ncon
         if(gr(r).eq.zero) cycle
         do itp=1,3
            phres%dgval(itp,r,1)=phres%dgval(itp,r,1)+tpf(itp)*ff*gr(r)
         enddo
      enddo
   endif
   if(moded.gt.1) then
      do r=1,ncon
         do s=r,ncon
            w2=gr(r)*gr(s)
            do m=1,nf
               if(ex(m).ne.zero) w2=w2-ex(m)*av(r,m)*av(s,m)/lm(m)**2
            enddo
            if(w2.ne.zero) phres%d2gval(ixsym(r,s),1)=&
                 phres%d2gval(ixsym(r,s),1)+tpf(1)*ff*w2
         enddo
      enddo
   endif
   end subroutine addterm
 end subroutine mqmqa_excess2

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine mqmqa_asymsets2
!\begin{verbatim}
 subroutine mqmqa_asymsets2(catbin,ia,ib,ix,iy,s1,s2)
! Claude 2026.11.06, moved out of mqmqa_excess2 2026.11.07 to be used also
! by list_mqmqa_asym2.  Several anions: the constituents asymmetric with the
! first (s1) and second (s2) constituent of a binary, either the cations
! ia-ib with anion ix (catbin true) or the anions ix-iy with cation ia.
! All indices are sublattice indices.
   implicit none
   logical catbin,s1(*),s2(*)
   integer ia,ib,ix,iy
!\end{verbatim}
   integer i,e,t,n,nc,na
   logical found
   nc=mqmqa_data%ncon1
   na=mqmqa_data%ncon2
   if(catbin) then
      n=nc
   else
      n=na
   endif
   s1(1:n)=.FALSE.; s2(1:n)=.FALSE.
   if(catbin) then
      s1(ia)=.TRUE.; s2(ib)=.TRUE.
      do i=1,nc
         if(i.eq.ia .or. i.eq.ib) cycle
! an exception for the ternary ia-ib-i replaces the group rule
         found=.FALSE.
         do e=1,mqmqa_data%nexc
            if(mqmqa_data%excat(5,e).ne.0 .and. mqmqa_data%excat(5,e).ne.ix) &
                 cycle
            if(.not.(any(mqmqa_data%excat(1:3,e).eq.ia) .and. &
                 any(mqmqa_data%excat(1:3,e).eq.ib) .and. &
                 any(mqmqa_data%excat(1:3,e).eq.i))) cycle
            found=.TRUE.
            t=mqmqa_data%excat(4,e)
            if(t.eq.ib) s1(i)=.TRUE.
            if(t.eq.ia) s2(i)=.TRUE.
            exit
         enddo
         if(found .or. .not.allocated(mqmqa_data%catgroup)) cycle
         if(mqmqa_data%catgroup(ia).ne.mqmqa_data%catgroup(ib)) then
            if(mqmqa_data%catgroup(i).eq.mqmqa_data%catgroup(ia)) then
               s1(i)=.TRUE.
            elseif(mqmqa_data%catgroup(i).eq.mqmqa_data%catgroup(ib)) then
               s2(i)=.TRUE.
            endif
         endif
      enddo
   else
      s1(ix)=.TRUE.; s2(iy)=.TRUE.
      if(.not.allocated(mqmqa_data%angroup)) goto 1000
      if(mqmqa_data%angroup(ix).eq.mqmqa_data%angroup(iy)) goto 1000
      do i=1,na
         if(i.eq.ix .or. i.eq.iy) cycle
         if(mqmqa_data%angroup(i).eq.mqmqa_data%angroup(ix)) then
            s1(i)=.TRUE.
         elseif(mqmqa_data%angroup(i).eq.mqmqa_data%angroup(iy)) then
            s2(i)=.TRUE.
         endif
      enddo
   endif
1000 continue
   return
 end subroutine mqmqa_asymsets2

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine list_mqmqa_asym2
!\begin{verbatim}
 subroutine list_mqmqa_asym2(what)
! Claude 2026.11.07: LIST PHASE ... QUADS and TERNARY_ASYM for an MQMQA phase.
! The quads are listed with letters, cations A, B, C ..., anions x, y, z ...
! and the quad AB/XY is w_ABxy.  The chemical groups, the exceptions and the
! asymmetry of each cation ternary (for each anion) and each anion ternary
! are listed with the cation and anion names.  The asymmetries are those
! used by mqmqa_excess2 (via mqmqa_asymsets2), for one anion from tersys.
! what=1: letters and quads, 2: groups and ternaries, 3: all
   implicit none
   integer what
!\end{verbatim}
   integer nc,na,lokph,ncon,q,i,j,k,ix,e,ip,g,ng,nter,nasym,mm,kter
   integer w(3)
   character text*256
   character(len=24), allocatable :: cn(:),an(:)
   logical, allocatable :: s1(:),s2(:)
   character(len=26), parameter :: catlet='ABCDEFGHIJKLMNOPQRSTUVWXYZ'
   character(len=26), parameter :: anlet='xyzuvwtsrqponmlkjihgfedcba'
!
   nc=mqmqa_data%ncon1
   na=mqmqa_data%ncon2
   if(nc.gt.26 .or. na.gt.26) then
      write(kou,*)'3XQ Too many cations or anions to use letters'
      goto 1000
   endif
   do lokph=1,noofph
      if(btest(phlista(lokph)%status1,PHMQMQX)) goto 100
   enddo
   write(kou,*)'3XQ No MQMQA phase'
   goto 1000
100 continue
   ncon=phlista(lokph)%tnooffr
! the cation and anion names
   allocate(cn(nc),an(na))
   do i=1,nc
      cn(i)=splista(mqmqa_data%cat2species(i))%symbol
   enddo
   if(allocated(mqmqa_data%an2species)) then
      do i=1,na
         an(i)=splista(mqmqa_data%an2species(i))%symbol
      enddo
   else
! one anion, its species index is in contyp(14) of a pair quad A/X
      do q=1,ncon
         if(mqmqa_data%contyp(5,q).gt.0) exit
      enddo
      an(1)=splista(mqmqa_data%contyp(14,q))%symbol
   endif
   if(what.eq.2) then
      write(kou,105)trim(phlista(lokph)%name),nc,na
105   format(/'3XQ MQMQA phase ',a,' with',i3,' cations and',i3,' anions')
      goto 150
   endif
   write(kou,110)trim(phlista(lokph)%name),nc,na,ncon
110 format(/'3XQ MQMQA phase ',a,' with',i3,' cations,',i3,' anions and',&
        i4,' quads'/'Cations are denoted A, B, C ..., anions x, y, z ...',&
        ' and the quad AB/XY is w_ABxy')
! the cations and anions with their letters
   text='Cations:'; ip=11
   do i=1,nc
      call addtext(catlet(i:i)//'='//trim(cn(i)))
   enddo
   write(kou,'(a)')trim(text)
   text='Anions:'; ip=11
   do i=1,na
      call addtext(anlet(i:i)//'='//trim(an(i)))
   enddo
   write(kou,'(a)')trim(text)
! the quads, 3 on each line
   write(kou,'(/a)')'Quads:'
   call list_quads_as_species(kou,.TRUE.)
   if(what.eq.1) goto 1000
150 continue
! chemical groups, the group numbers are common for cations and anions
   write(kou,'(/a)')'Chemical groups:'
   ng=0
   if(allocated(mqmqa_data%catgroup)) ng=maxval(mqmqa_data%catgroup)
   if(allocated(mqmqa_data%angroup)) ng=max(ng,maxval(mqmqa_data%angroup))
   if(ng.eq.0) write(kou,'(a)')'  none'
! the groups are numbered 1, 2, ... in the listing, the internal numbers have
! gaps for groups with no selected constituent
   mm=0
   do g=1,ng
      text=' '
      ip=9
      if(allocated(mqmqa_data%catgroup)) then
         do i=1,nc
            if(mqmqa_data%catgroup(i).eq.g) call addname(cn(i))
         enddo
      endif
      if(allocated(mqmqa_data%angroup)) then
         do i=1,na
            if(mqmqa_data%angroup(i).eq.g) call addname(an(i))
         enddo
      endif
      if(ip.gt.9) then
         mm=mm+1
         write(text(1:6),'(i5,":")')mm
         write(kou,'(a)')trim(text(1:ip-3))
      endif
   enddo
! exceptions
   if(mqmqa_data%nexc.eq.0) then
      write(kou,'(/a)')'Exceptions: none'
   else
      write(kou,'(/a)')'Exceptions:'
   endif
   do e=1,mqmqa_data%nexc
      text='  '//trim(cn(mqmqa_data%excat(1,e)))//'-'//&
           trim(cn(mqmqa_data%excat(2,e)))//'-'//&
           trim(cn(mqmqa_data%excat(3,e)))
      if(mqmqa_data%excat(5,e).gt.0) then
         text=trim(text)//'/'//an(mqmqa_data%excat(5,e))
      else
         text=trim(text)//' all anions'
      endif
      if(mqmqa_data%excat(4,e).gt.0) then
         text(24:)='Toop, '//trim(cn(mqmqa_data%excat(4,e)))//&
              ' is the asymmetric cation'
      else
         text(24:)='Kohler'
      endif
      write(kou,'(a)')trim(text)
   enddo
! the ternaries
   allocate(s1(max(nc,na)),s2(max(nc,na)))
   write(kou,'(/a)')'Ternary systems:'
   nter=0; nasym=0
   if(na.eq.1) then
! one anion, the asymmetries are in tersys, isasym(1..3) is 1 for a Toop
! cation.  In a binary a-b with the third c, c is with b if a is Toop and
! with a if b is Toop.
      if(.not.allocated(tersys)) goto 190
      do e=1,size(tersys)
         i=tersys(e)%el(1); j=tersys(e)%el(2); k=tersys(e)%el(3)
         nter=nter+1
         w(1)=toopwith(i,j,tersys(e)%isasym(1),tersys(e)%isasym(2))
         w(2)=toopwith(i,k,tersys(e)%isasym(1),tersys(e)%isasym(3))
         w(3)=toopwith(j,k,tersys(e)%isasym(2),tersys(e)%isasym(3))
         call oneline(trim(cn(i))//'-'//trim(cn(j))//'-'//trim(cn(k))//'/'//&
              trim(an(1)),cn,'cation',i,j,k)
      enddo
      goto 190
   endif
! Bo 2026.11.07: the same cation ternary with different anions together
   do i=1,nc-2
      do j=i+1,nc-1
         do k=j+1,nc
            do ix=1,na
               nter=nter+1
               call mqmqa_asymsets2(.TRUE.,i,j,ix,ix,s1,s2)
               w(1)=withwho(i,j,k)
               call mqmqa_asymsets2(.TRUE.,i,k,ix,ix,s1,s2)
               w(2)=withwho(i,k,j)
               call mqmqa_asymsets2(.TRUE.,j,k,ix,ix,s1,s2)
               w(3)=withwho(j,k,i)
               call oneline(trim(cn(i))//'-'//trim(cn(j))//'-'//&
                    trim(cn(k))//'/'//trim(an(ix)),cn,'cation',i,j,k)
            enddo
         enddo
      enddo
   enddo
! anion ternaries, the asymmetry does not depend on the cation
   do i=1,na-2
      do j=i+1,na-1
         do k=j+1,na
            nter=nter+1
            call mqmqa_asymsets2(.FALSE.,1,1,i,j,s1,s2)
            w(1)=withwho(i,j,k)
            call mqmqa_asymsets2(.FALSE.,1,1,i,k,s1,s2)
            w(2)=withwho(i,k,j)
            call mqmqa_asymsets2(.FALSE.,1,1,j,k,s1,s2)
            w(3)=withwho(j,k,i)
            call oneline(trim(an(i))//'-'//trim(an(j))//'-'//trim(an(k))//&
                 ' all cations',an,'anion',i,j,k)
         enddo
      enddo
   enddo
190 continue
   if(nter.eq.0) then
      write(kou,'(a)')'  none'
   else
      write(kou,210)nasym,nter
210   format('Asymmetric ternaries:',i4,' of',i4)
   endif
1000 continue
   return
 contains
!------------------------------------------------------------------
   subroutine addtext(str)
! add str to text, write the line when full
   character(len=*) str
   if(ip+len(str).gt.78) then
      write(kou,'(a)')trim(text)
      text=' '; ip=11
   endif
   text(ip:)=str
   ip=ip+len(str)+3
   end subroutine addtext
!------------------------------------------------------------------
   subroutine addname(str)
! add a name followed by a comma to a group line, write the line when full
   character(len=*) str
   if(ip+len_trim(str).gt.76) then
      write(kou,'(a)')trim(text)
      text=' '; ip=9
   endif
   text(ip:)=trim(str)//','
   ip=ip+len_trim(str)+2
   end subroutine addname
!------------------------------------------------------------------
   integer function withwho(a,b,c)
! c is asymmetric with a or b in the binary a-b, 0 if symmetric
   integer a,b,c
   withwho=0
   if(s1(c)) then
      withwho=a
   elseif(s2(c)) then
      withwho=b
   endif
   end function withwho
!------------------------------------------------------------------
   integer function toopwith(a,b,ta,tb)
! one anion: the third constituent is with b if a is Toop (ta=1), with a if
! b is Toop (tb=1), 0 if symmetric
   integer a,b,ta,tb
   toopwith=0
   if(ta.eq.1 .and. tb.ne.1) then
      toopwith=b
   elseif(tb.eq.1 .and. ta.ne.1) then
      toopwith=a
   endif
   end function toopwith
!------------------------------------------------------------------
   subroutine oneline(tname,nm,kind,i,j,k)
! one line for the ternary i-j-k using w(1..3), nm are the names, kind is
! cation or anion
   character(len=*) tname,nm(*),kind
   integer i,j,k
   character res*64
   if(all(w.eq.0)) then
      res='Kohler'
   else
      nasym=nasym+1
      res='asymmetric, not Toop'
! Toop t: in t-o1 the third o2 is with o1, in t-o2 o1 is with o2
! and in o1-o2 t is symmetric
      if(w(1).eq.0 .and. w(2).eq.i .and. w(3).eq.j) then
         res='Toop, '//trim(nm(k))//' is the asymmetric '//kind
      elseif(w(2).eq.0 .and. w(1).eq.i .and. w(3).eq.k) then
         res='Toop, '//trim(nm(j))//' is the asymmetric '//kind
      elseif(w(3).eq.0 .and. w(1).eq.j .and. w(2).eq.k) then
         res='Toop, '//trim(nm(i))//' is the asymmetric '//kind
      endif
   endif
   text='  '//tname
   text(max(len_trim(text)+3,24):)=res
   write(kou,'(a)')trim(text)
   end subroutine oneline
!
   subroutine boneline(tname,nm,kind,i,j,k,kter)
! modified to include ternary number .... not needed AMEND PH ... ASYM lists
! one line for the ternary i-j-k using w(1..3), nm are the names, kind is
! cation or anion
   character(len=*) tname,nm(*),kind
   integer i,j,k,kter
   character res*64
   if(all(w.eq.0)) then
      res='Kohler'
   else
      nasym=nasym+1
      res='asymmetric, not Toop'
! Toop t: in t-o1 the third o2 is with o1, in t-o2 o1 is with o2
! and in o1-o2 t is symmetric
      if(w(1).eq.0 .and. w(2).eq.i .and. w(3).eq.j) then
         res='Toop, '//trim(nm(k))//' is the asymmetric '//kind
      elseif(w(2).eq.0 .and. w(1).eq.i .and. w(3).eq.k) then
         res='Toop, '//trim(nm(j))//' is the asymmetric '//kind
      elseif(w(3).eq.0 .and. w(1).eq.j .and. w(2).eq.k) then
         res='Toop, '//trim(nm(i))//' is the asymmetric '//kind
      endif
   endif
   text='  '//tname
   text(max(len_trim(text)+3,24):)=res
   write(kou,'(i2,a)')kter,trim(text)
   end subroutine boneline
!
 end subroutine list_mqmqa_asym2

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine list_mqmqa_var2
!\begin{verbatim}
 subroutine list_mqmqa_var2(phres)
! Claude 2026.11.07: LIST PHASE ... VARIABLES for an MQMQA phase with 2 or
! more anions.  Lists the current quad fractions w_ABxy, the pair fractions
! W_A/x, the coordination-equivalent fractions y_A and y_x and for each binary
! the varkappa (G type) and xi (Q type) sums used by mqmqa_excess2, first
! as a table with values and then as expressions of the quad fractions.
! Letters as in list_mqmqa_asym2.
   implicit none
   type(gtp_phase_varres), pointer :: phres
!\end{verbatim}
   integer nc,na,lokph,ncon,q,i,j,k,l,ia,ib,ix,iy,ip
   double precision chi1,chi2,chid,xi1,xi2,w
   double precision, allocatable :: pf(:,:)
   integer, allocatable :: qc(:,:),qa(:,:)
   double precision, allocatable :: wq(:),wx(:)
   logical, allocatable :: in1(:),in2(:),ind(:)
   character(len=6), allocatable :: qn(:)
   logical, allocatable :: s1(:),s2(:)
   character text*256
   character(len=26), parameter :: catlet='ABCDEFGHIJKLMNOPQRSTUVWXYZ'
   character(len=26), parameter :: anlet='xyzuvwtsrqponmlkjihgfedcba'
!
   nc=mqmqa_data%ncon1
   na=mqmqa_data%ncon2
   lokph=phres%phlink
   if(.not.btest(phlista(lokph)%status1,PHMQMQA)) then
      write(kou,*)'3XQ This is not the MQMQA liquid phase'
      goto 1000
   endif
   if(nc.gt.26 .or. na.gt.26) then
      write(kou,*)'3XQ Too many cations or anions to use letters'
      goto 1000
   endif
   ncon=phlista(lokph)%tnooffr
   allocate(qc(2,ncon),qa(2,ncon),pf(nc,na))
   allocate(s1(max(nc,na)),s2(max(nc,na)))
   allocate(wq(ncon),wx(ncon),in1(ncon),in2(ncon),ind(ncon),qn(ncon))
   do q=1,ncon
      call mqmqa_quad_cat_an(q,qc(1,q),qc(2,q),qa(1,q),qa(2,q))
      qn(q)='w_'//catlet(qc(1,q):qc(1,q))//catlet(qc(2,q):qc(2,q))//&
           anlet(qa(1,q):qa(1,q))//anlet(qa(2,q):qa(2,q))
   enddo
   write(kou,100)trim(phlista(lokph)%name),nc,na,ncon
100 format(/'3XQ MQMQA phase ',a,' with',i3,' cations,',i3,' anions and',&
        i4,' quads'/'Letters as in LIST PHASE ... QUADS')
! quad fractions, 3 on each line
   write(kou,'(/a)')'Quad fractions:'
   text=' '; ip=1
   do q=1,ncon
      write(text(ip:),110)catlet(qc(1,q):qc(1,q))//catlet(qc(2,q):qc(2,q))//&
           anlet(qa(1,q):qa(1,q))//anlet(qa(2,q):qa(2,q)),phres%yfr(q)
110   format('w_',a4,'=',1pe12.5)
      ip=ip+22
      if(ip.gt.60 .or. q.eq.ncon) then
         write(kou,'(a)')trim(text)
         text=' '; ip=1
      endif
   enddo
! pair fractions, each cation-anion corner of a quad counts 1/4
   pf=zero
   do q=1,ncon
      do i=1,2
         do j=1,2
            pf(qc(i,q),qa(j,q))=pf(qc(i,q),qa(j,q))+0.25D0*phres%yfr(q)
         enddo
      enddo
   enddo
   write(kou,120)
120 format(/'FNN pair fractions W_A/x (each cation-anion corner of a quad',&
        ' counts 1/4)'/'and the coordination-equivalent fractions',&
        ' y_A and y_x (sums of W_A/x)')
   text=' '
   do ix=1,na
      text(12+13*(ix-1):)=anlet(ix:ix)
   enddo
   text(11+13*na:)='y_A'
   write(kou,'(a)')trim(text)
   do i=1,nc
      write(kou,130)catlet(i:i),(pf(i,ix),ix=1,na),sum(pf(i,:))
130   format(2x,a1,2x,27(1pe13.5))
   enddo
   write(kou,140)(sum(pf(:,ix)),ix=1,na)
140 format(' y_x ',26(1pe13.5))
! cation binaries for each anion and anion binaries for each cation
   write(kou,200)
200 format(/'Binary fractions used by the excess parameters.  S1 and S2',&
        ' are the first'/'constituent of the binary and those asymmetric',&
        ' with it.  vk (varkappa)'/'are the G type and xi the Q type',&
        ' fractions.'/'For the binary AB/x, ij/k is AB/x and ji/k is BA/x.'/&
        '  binary  S1      S2       vk_ij/k      vk_ji/k',&
        '      xi_ij/k      xi_ji/k')
   do ix=1,na
      do ia=1,nc-1
         do ib=ia+1,nc
            call binsums(.TRUE.,ia,ib,ix,ix)
            call oneline(catlet(ia:ia)//catlet(ib:ib)//'/'//anlet(ix:ix),&
                 catlet,nc)
         enddo
      enddo
   enddo
   do ia=1,nc
      do ix=1,na-1
         do iy=ix+1,na
            call binsums(.FALSE.,ia,ia,ix,iy)
            call oneline(anlet(ix:ix)//anlet(iy:iy)//'/'//catlet(ia:ia),&
                 anlet,na)
         enddo
      enddo
   enddo
! the same as expressions of the quad fractions
   write(kou,300)
300 format(/'The binary fractions as expressions of the quad fractions.',&
        '  In AB/x the'/'quads with anion x count 1 and those with x and',&
        ' another anion 0.5.'/'vk_AB/x sums the quads with only S1',&
        ' cations, vk_BA/x only S2'/'and D only S1 or S2.'/&
        'xi_AB/x and xi_BA/x are sums of the FNN pair fractions W_A/x,',&
        ' as quads'/&
        'W_A/x = w_AAxx + 0.5*(w_ABxx + w_AAxy) + 0.25*w_ABxy, with one',&
        ' anion'/'W_A/x = w_AA + 0.5*sum_B w_AB.')
   do ix=1,na
      do ia=1,nc-1
         do ib=ia+1,nc
            call binsums(.TRUE.,ia,ib,ix,ix)
            call expressions(catlet(ia:ia)//catlet(ib:ib)//'/'//&
                 anlet(ix:ix),.TRUE.,ia,ix)
         enddo
      enddo
   enddo
   do ia=1,nc
      do ix=1,na-1
         do iy=ix+1,na
            call binsums(.FALSE.,ia,ia,ix,iy)
            call expressions(anlet(ix:ix)//anlet(iy:iy)//'/'//&
                 catlet(ia:ia),.FALSE.,ia,ix)
         enddo
      enddo
   enddo
1000 continue
   return
 contains
!------------------------------------------------------------------
   subroutine binsums(catbin,ja,jb,jx,jy)
! the sums for the cation binary ja-jb with anion jx (catbin true) or the
! anion binary jx-jy with cation ja.  Sets s1, s2, the weights wq, the
! quads in vk_1 (in1), vk_2 (in2) and the denominator (ind) and the values
   logical catbin
   integer ja,jb,jx,jy
   integer m,i,j,k,l
   call mqmqa_asymsets2(catbin,ja,jb,jx,jy,s1,s2)
   chi1=zero; chi2=zero; chid=zero; xi1=zero; xi2=zero
   do m=1,ncon
      i=qc(1,m); j=qc(2,m); k=qa(1,m); l=qa(2,m)
      wq(m)=zero
      if(catbin) then
         if(k.eq.jx .and. l.eq.jx) then
            wq(m)=one
         elseif(k.eq.jx .or. l.eq.jx) then
            wq(m)=0.5D0
         endif
         in1(m)=s1(i) .and. s1(j)
         in2(m)=s2(i) .and. s2(j)
         ind(m)=(s1(i).or.s2(i)) .and. (s1(j).or.s2(j))
      else
         if(i.eq.ja .and. j.eq.ja) then
            wq(m)=one
         elseif(i.eq.ja .or. j.eq.ja) then
            wq(m)=0.5D0
         endif
         in1(m)=s1(k) .and. s1(l)
         in2(m)=s2(k) .and. s2(l)
         ind(m)=(s1(k).or.s2(k)) .and. (s1(l).or.s2(l))
      endif
      if(wq(m).eq.zero) then
         in1(m)=.FALSE.; in2(m)=.FALSE.; ind(m)=.FALSE.
      endif
      if(in1(m)) chi1=chi1+wq(m)*phres%yfr(m)
      if(in2(m)) chi2=chi2+wq(m)*phres%yfr(m)
      if(ind(m)) chid=chid+wq(m)*phres%yfr(m)
   enddo
   if(catbin) then
      do i=1,nc
         if(s1(i)) xi1=xi1+pf(i,jx)
         if(s2(i)) xi2=xi2+pf(i,jx)
      enddo
   else
      do k=1,na
         if(s1(k)) xi1=xi1+pf(ja,k)
         if(s2(k)) xi2=xi2+pf(ja,k)
      enddo
   endif
   if(chid.gt.zero) then
      chi1=chi1/chid; chi2=chi2/chid
   endif
   end subroutine binsums
!------------------------------------------------------------------
   subroutine oneline(bname,let,n)
! one line for a binary, let are the letters of the n constituents
   character(len=*) bname,let
   integer n
   integer m,jp
   text='  '//bname
   jp=11
   do m=1,n
      if(s1(m)) then
         text(jp:jp)=let(m:m); jp=jp+1
      endif
   enddo
   jp=max(jp+1,19)
   do m=1,n
      if(s2(m)) then
         text(jp:jp)=let(m:m); jp=jp+1
      endif
   enddo
   jp=max(jp+1,25)
   write(text(jp:),'(4(1pe13.5))')chi1,chi2,xi1,xi2
   write(kou,'(a)')trim(text)
   end subroutine oneline
!------------------------------------------------------------------
   subroutine expressions(bname,catbin,ja,jx)
! write vk_AB/x, vk_BA/x, D, xi_AB/x and xi_BA/x of the binary bname=AB/x
! as expressions, rname is BA/x
   character(len=*) bname
   logical catbin
   integer ja,jx
   character rname*4
   rname=bname(2:2)//bname(1:1)//bname(3:4)
   write(kou,'(/2x,a)')bname
   text='    vk_'//bname//' ='
   write(text(15:),'(1pe12.5)')chi1
   call quadsum(in1,'('); call putstr(')/D')
   write(kou,'(a)')trim(text)
   text='    vk_'//rname//' ='
   write(text(15:),'(1pe12.5)')chi2
   call quadsum(in2,'('); call putstr(')/D')
   write(kou,'(a)')trim(text)
   text='    D       ='
   write(text(15:),'(1pe12.5)')chid
   call quadsum(ind,' ')
   write(kou,'(a)')trim(text)
   text='    xi_'//bname//' ='
   write(text(15:),'(1pe12.5)')xi1
   call pairsum(s1,catbin,ja,jx)
   write(kou,'(a)')trim(text)
   text='    xi_'//rname//' ='
   write(text(15:),'(1pe12.5)')xi2
   call pairsum(s2,catbin,ja,jx)
   write(kou,'(a)')trim(text)
   end subroutine expressions
!------------------------------------------------------------------
   subroutine quadsum(inq,open)
! add " = " and the sum of the quads in inq, first weight 1 then 0.5
   logical inq(*)
   character(len=1) open
   integer m,nh
   logical first
   ip=len_trim(text)+2
   call putstr('= ')
   if(open.ne.' ') call putstr(open)
   first=.TRUE.
   do m=1,ncon
      if(inq(m) .and. wq(m).eq.one) then
         if(.not.first) call putstr('+')
         call putstr(trim(qn(m)))
         first=.FALSE.
      endif
   enddo
   nh=0
   do m=1,ncon
      if(inq(m) .and. wq(m).eq.0.5D0) nh=nh+1
   enddo
   if(nh.eq.1) then
      if(.not.first) call putstr('+')
      do m=1,ncon
         if(inq(m) .and. wq(m).eq.0.5D0) call putstr('0.5*'//trim(qn(m)))
      enddo
   elseif(nh.gt.1) then
      if(.not.first) call putstr('+')
      call putstr('0.5*(')
      first=.TRUE.
      do m=1,ncon
         if(inq(m) .and. wq(m).eq.0.5D0) then
            if(.not.first) call putstr('+')
            call putstr(trim(qn(m)))
            first=.FALSE.
         endif
      enddo
      call putstr(')')
   elseif(first) then
      call putstr('0')
   endif
   end subroutine quadsum
!------------------------------------------------------------------
   subroutine pairsum(sx,catbin,ja,jx)
! add " = " and the sum of the pair fractions W_A/x of the constituents in sx
! as a sum of quad fractions, each corner i/k of a quad with i and k
! in the binary counts 1/4, i.e. weights 1, 0.5 or 0.25
   logical sx(*),catbin
   integer ja,jx
   integer m,r,s
   logical first
   do m=1,ncon
      wx(m)=zero
      do s=1,2
         do r=1,2
            if(catbin) then
               if(qa(r,m).eq.jx .and. sx(qc(s,m))) wx(m)=wx(m)+0.25D0
            else
               if(qc(s,m).eq.ja .and. sx(qa(r,m))) wx(m)=wx(m)+0.25D0
            endif
         enddo
      enddo
   enddo
   ip=len_trim(text)+2
   call putstr('= ')
   first=.TRUE.
   call weightsum(one,'',first)
   call weightsum(0.5D0,'0.5*',first)
   call weightsum(0.25D0,'0.25*',first)
   end subroutine pairsum
!------------------------------------------------------------------
   subroutine weightsum(wt,fact,first)
! add the quads with weight wt in wx, fact*(..) if more than one
   double precision wt
   character(len=*) fact
   logical first
   integer m,nw
   logical one1
   nw=0
   do m=1,ncon
      if(wx(m).eq.wt) nw=nw+1
   enddo
   if(nw.eq.0) return
   if(.not.first) call putstr(' + ')
   if(fact.ne.'') call putstr(fact)
   if(fact.ne.'' .and. nw.gt.1) call putstr('(')
   one1=.TRUE.
   do m=1,ncon
      if(wx(m).eq.wt) then
         if(.not.one1) call putstr('+')
         call putstr(trim(qn(m)))
         one1=.FALSE.
      endif
   enddo
   if(fact.ne.'' .and. nw.gt.1) call putstr(')')
   first=.FALSE.
   end subroutine weightsum
!------------------------------------------------------------------
   subroutine putstr(str)
! add str to text at ip, write the line and continue indented when full
   character(len=*) str
   if(ip+len(str).gt.79) then
      write(kou,'(a)')trim(text)
      text=' '; ip=30
   endif
   text(ip:)=str
   ip=ip+len(str)
   end subroutine putstr
 end subroutine list_mqmqa_var2

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable integer function mqmqa_quad_of_species
!\begin{verbatim}
 integer function mqmqa_quad_of_species(loksp)
! Claude 2026.11.07: the constituent (quad) index in the MQMQA phase of the
! species with location loksp, 0 if it is not a constituent.  Used in
! LIST MQMQA_SPECIAL ... QUADS as the species are listed alphabetically.
   implicit none
   integer loksp
!\end{verbatim}
   integer lokph,q
   mqmqa_quad_of_species=0
   do lokph=1,noofph
      if(.not.btest(phlista(lokph)%status1,PHMQMQA)) cycle
      do q=1,phlista(lokph)%tnooffr
         if(phlista(lokph)%constitlist(q).eq.loksp) then
            mqmqa_quad_of_species=q
            goto 1000
         endif
      enddo
   enddo
1000 continue
   return
 end function mqmqa_quad_of_species

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine list_quads_as_species
!\begin{verbatim}
 subroutine list_quads_as_species(lut,short)
! Claude 2026.11.07: LIST QUADS AS_SPECIES, one line for each quad with its
! identifier w_ABxy and species name, e.g. "w_AAxx  K/CL-Q".  Cations are
! upper case letters A, B, ... and anions lower case x, y, ... in the order
! of the sublattice constituents.  For one or several anions.
! LIST QUADS SHORT (short=.TRUE.): 3 quads on each line with their index.
   implicit none
   integer lut
   logical short
!\end{verbatim}
   integer lokph,q,jj,kk,nc2,na2,cc(2),aa(2),ip
   character text*80
   character(len=26), parameter :: catlet='ABCDEFGHIJKLMNOPQRSTUVWXYZ'
   character(len=26), parameter :: anlet='xyzuvwtsrqponmlkjihgfedcba'
!
   if(mqmqa_data%ncon1.gt.26 .or. mqmqa_data%ncon2.gt.26) then
      write(kou,*)'3XQ Too many cations or anions to use letters'
      goto 1000
   endif
   do lokph=1,noofph
      if(btest(phlista(lokph)%status1,PHMQMQA)) goto 100
   enddo
   write(kou,*)'3XQ No MQMQA phase'
   goto 1000
100 continue
   text=' '; ip=1
   do q=1,phlista(lokph)%tnooffr
! contyp(11..14,q) >0 cation index, <0 anion index, for a pair A/X only
! 11 and 12 are used (13 and 14 are species indices)
      kk=14
      if(mqmqa_data%contyp(5,q).gt.0) kk=12
      nc2=0; na2=0; cc=0; aa=0
      do jj=11,kk
         if(mqmqa_data%contyp(jj,q).gt.0 .and. nc2.lt.2) then
            nc2=nc2+1; cc(nc2)=mqmqa_data%contyp(jj,q)
         elseif(mqmqa_data%contyp(jj,q).lt.0 .and. na2.lt.2) then
            na2=na2+1; aa(na2)=-mqmqa_data%contyp(jj,q)
         endif
      enddo
      if(nc2.eq.1) cc(2)=cc(1)
      if(na2.eq.1) aa(2)=aa(1)
      if(any(cc.le.0) .or. any(aa.le.0)) then
         write(lut,'(a,i4)')'3XQ cannot identify quad ',q
         cycle
      endif
      if(short) then
         write(text(ip:),120)q,catlet(cc(1):cc(1))//catlet(cc(2):cc(2))//&
              anlet(aa(1):aa(1))//anlet(aa(2):aa(2)),&
              splista(phlista(lokph)%constitlist(q))%symbol(1:14)
120      format(i3,1x,'w_',a4,1x,a14)
         ip=ip+26
         if(ip.gt.70) then
            write(lut,'(a)')trim(text)
            text=' '; ip=1
         endif
      else
         write(lut,110)catlet(cc(1):cc(1))//catlet(cc(2):cc(2))//&
              anlet(aa(1):aa(1))//anlet(aa(2):aa(2)),&
              trim(splista(phlista(lokph)%constitlist(q))%symbol)
110      format('w_',a4,2x,a)
      endif
   enddo
   if(short .and. ip.gt.1) write(lut,'(a)')trim(text)
1000 continue
   return
 end subroutine list_quads_as_species

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine list_mqmqa_quad_details
!\begin{verbatim}
 subroutine list_mqmqa_quad_details(lut,ceq)
! Claude 2026.11.07: the quads with elements, stoichiometry and bonds (Z),
! moved from the LIST MQMQA_SPECIAL ... QUADS command in pmon7.
! Used in LIST PHASE ... MQMQA_SPECIAL.  The species are listed in
! alphabetical order.
   implicit none
   integer lut
   TYPE(gtp_equilibrium_data), pointer :: ceq
!\end{verbatim}
   integer i1,i2,j4,loksp,jquad,iphl(maxel)
   double precision stoik(maxel),xxx,xxy,mass,h298,s298,quadbonds(4)
   character name1*24,name2*24,dummy*24,ellist(maxel)*2
!
   jquad=0
   write(lut,1679)
1679 format(/'Specie Loc Name',16x,'Elements, stoichiometry, bonds')
   qlista: do i1=1,nosp()
      call get_species_location(i1,loksp,name1)
      if(gx%bmperr.ne.0) goto 1000
      if(index(name1,'-Q').le.0) cycle qlista
! this is a species that is a quad
      jquad=jquad+1
      call get_species_component_data(loksp,i2,iphl,stoik,xxx,xxy,ceq)
      if(gx%bmperr.ne.0) goto 1000
      do j4=1,i2
! pick up element symbols
         call get_element_data(iphl(j4),ellist(j4),name2,&
              dummy,mass,h298,s298)
      enddo
      write(lut,1680)i1,loksp,name1,(ellist(j4),stoik(j4),j4=1,i2)
1680  format(3x,i3,i4,1x,a,1x,4(a2,F8.6,1x))
! mqmqa_quadbonds needs the constituent index, not jquad
      j4=mqmqa_quad_of_species(loksp)
      if(j4.le.0) cycle qlista
      call mqmqa_quadbonds(j4,quadbonds)
      if(i2.eq.2) then
         write(lut,1681)(quadbonds(j4),j4=1,3)
      else
         write(lut,1681)(quadbonds(j4),j4=1,i2)
      endif
1681  format(26x,'bonds: ',4(F10.6,1x))
   enddo qlista
   if(jquad.eq.0) write(lut,*)'No MQMQA quads found'
1000 continue
   return
 end subroutine list_mqmqa_quad_details

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine mqmqa_addhess
!\begin{verbatim}
 subroutine mqmqa_addhess(ncon,ldh,cq,yq,uu,ww,ratio,h2q)
! Claude 2026.10.15: add the second derivatives of T = M*ln(f) to h2q
! where M = sum_q cq(q)*yq(q) and f is a fraction:
!   ratio=.FALSE.: f linear in y, uu(i) = (df/dy_i)/f
!   ratio=.TRUE.:  f = A/B, A and B linear, uu(i)=(dA/dy_i)/A, ww(i)=(dB/dy_i)/B
! d2T/dy_i dy_j = cq_i*phi_j + cq_j*phi_i + M*phi_ij with phi=ln(f)
!   phi_i = uu_i - ww_i,  phi_ij = -uu_i*uu_j + ww_i*ww_j
   implicit none
! ldh is the declared leading dimension of h2q in the calling routine
   integer ncon,ldh
   logical ratio
   double precision cq(*),yq(*),uu(*),ww(*),h2q(ldh,*)
!\end{verbatim}
   integer i,j
   double precision mm,phi(ncon)
   mm=zero
   do i=1,ncon
      mm=mm+cq(i)*yq(i)
   enddo
   if(mm.eq.zero .and. maxval(abs(cq(1:ncon))).eq.zero) goto 1000
   if(ratio) then
      phi(1:ncon)=uu(1:ncon)-ww(1:ncon)
   else
      phi(1:ncon)=uu(1:ncon)
   endif
   do j=1,ncon
      do i=1,ncon
         h2q(i,j)=h2q(i,j)+cq(i)*phi(j)+cq(j)*phi(i)-mm*uu(i)*uu(j)
         if(ratio) h2q(i,j)=h2q(i,j)+mm*ww(i)*ww(j)
      enddo
   enddo
1000 continue
   return
 end subroutine mqmqa_addhess

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!
 
!\addtotable subroutine calc_mqmqa
!\begin{verbatim}
 subroutine calc_mqmqa(lokph,phres,ceq,moded)
! Called from calcg_internal to calculate nonconfig G for the mqmqa phase
! another subroutine calculates the entropy using all data in phres%mqf
   implicit none
! Claude 2026.10.15: moded>1 means 2nd derivatives of excess are calculated
   integer lokph,moded
   type(gtp_phase_varres), pointer :: phres
   type(gtp_equilibrium_data), pointer :: ceq
!\end{verbatim}
! Most variables here are the same as in calcg_internal ...
   integer, parameter :: f1=50
   integer mqmqj,kend,s1,nofc2,ipy,lokfun,typty,itp,zp,nrealem,mqendx
   double precision vals(6),pyq,rtg,aff
   double precision, dimension(:), allocatable :: dpyq(:),d2pyq(:),d2vals(:)
!   double precision, dimension(:,:), allocatable :: dvals(:,:),affarr(:)
   double precision, dimension(:,:), allocatable :: dvals(:,:)
   double precision, dimension(:), allocatable :: affarr(:)
! for saving FNN reference energies
   double precision refg(f1,f1)
   double precision dummy1,dummy2
! for MQMQA minimal fractions
   TYPE(gtp_parcalc) :: gz
   TYPE(gtp_property), pointer :: proprec
   TYPE(gtp_endmember), pointer :: endmemrec
   TYPE(gtp_interaction), pointer :: intrec
   TYPE(gtp_pystack), pointer :: pystack
   TYPE(gtp_mqmqa_var), pointer :: mqf
! for handling excess parameters, just binary, use no mqmqa_data ksi arrays
   integer jq,isumx,tch,mqmqjy
   integer noofex,nqx,ncv,icv,dd
   logical, save :: once1=.true.
!   logical calc_alldvkij
!   logical ddebug
!   save oldmqmqa_model
!------------------------------------- 
! tch is level of debug output, 0=none, 3=max
!   write(*,*)'3XQ in calc_mqmqa'
   tch=0
   noofex=0
!   calc_alldvkij=.TRUE.
!   ddebug=.FALSE.
!   ddebug=.TRUE.
   if(tch.ge.1) write(*,*)'3XQ in calc_mqmqa nonconfig G'
   gz%nofc=phlista(lokph)%tnooffr
   nofc2=gz%nofc*(gz%nofc+1)/2
!   write(*,*)'3X allocating:',gz%nofc,nofc2
   allocate(dpyq(gz%nofc))
   allocate(d2pyq(nofc2))
   allocate(dvals(3,gz%nofc))
   allocate(d2vals(nofc2))
! this shortcut may be bad - but it works ---------------------------------
!   write(*,*)'3XQ assigning mqf pointer'
   mqf=>phres%mqmqaf
!   write(*,*)'3XQ assigning mqf pointer OK'
!-------------------
   allocate(affarr(mqf%npair))
   affarr=zero
   nullify(pystack)
   rtg=globaldata%rgas*ceq%tpval(1)
!   do s1=1,mqmqa_data%nconst
!      write(*,599)s1,(mqmqa_data%contyp(s2,s1),s2=1,14)
!599   format('3XQ contyp 7: ',i2,1x,4i2,1x,i3,1x,4i2,1x,i2,4i3)
!   enddo
   nrealem=0
!   refg=zero
   dummy2=zero
! list %pp
! %pp( quad , FNN index )
!   do mqmqj=1,mqmqa_data%nconst
!      write(*,17)'3XQ %pp: ',mqmqj,(mqmqa_data%pp(s1,mqmqj),s1=1,4)
!   enddo
!17 format(a,i3,4(1pe12.4))
!--------------------------------------
! Trying to understand the data structure.  List all species and some data
!   do mqmqj=1,noofsp
!      write(*,13)mqmqj,splista(mqmqj)%symbol,splista(mqmqj)%alphaindex,&
!           splista(mqmqj)%quadindex
!13    format('3XQ specie: ',i3,2x,a,2x,5i5)
!   enddo
!--------------------------------------
! debug output of varkappa mm moved to beginning of calc_mqmqa
   if(mqmqxcess .and. btest(phlista(lokph)%status1,PHMQMQX) .and. &
        mqmqa_data%nan.le.1) then
      write(*,*)'3XQ Debug output of quads, \varkappa_ij, \xi_ij and y_i/k'
!
! these variables are in the TYPE GTP_MQMQA_VAR
      nqx=mqmqa_data%nquad
      write(*,82)nqx
82    format('3XQ Quad fractions:',i3)
      write(*,84)(mqf%xquad(icv),icv=1,nqx)
84    format((8F8.5))
      ncv=size(mqf%compvar)
      write(*,78)ncv
78 format('3XQ varkappa_ij     varkappa_ji          xi_ij           xi_ji',i12)
!          123456789.123456123456789.123456.....123456789.123456123456789.123456
      do icv=1,ncv
         write(*,80)mqf%compvar(icv)%vk_ij,mqf%compvar(icv)%vk_ji,&
              mqf%compvar(icv)%xi_ij,mqf%compvar(icv)%xi_ji
80       format(2x,2(1pe16.8),5x,2(1pe16.8))
      enddo
!      write(*,86)mqmqa_data%ncat,(mqf%y_ik(icv),icv=1,mqmqa_data%ncat)
!86    format(/'3XQ y_i/k ',i2,': ',(7F9.6))
!      do icv=1,ncv
!         write(*,80)mqf%compvar(icv)%vk_ij,mqf%compvar(icv)%vk_ji,&
!              mqf%compvar(icv)%xi_ij,mqf%compvar(icv)%xi_ji
!80       format(2x,2(1pe16.8),5x,2(1pe16.8))
!      enddo
!      
      if(mqmqder) then
         write(*,*)'3XQ 2215 Derivatives of vk_ij relative to quads',ncv
         do icv=1,ncv
! Claude 2026.10.12: dvk_ij allocated at first use in new_mqmqa_excess
            if(.not.allocated(mqf%compvar(icv)%dvk_ij)) cycle
            write(*,79)'ij',(mqf%compvar(icv)%dvk_ij(dd),dd=1,nqx)
            write(*,79)'ji',(mqf%compvar(icv)%dvk_ji(dd),dd=1,nqx)
79          format('3XQ dvk',a,10(1pe12.4))
         enddo
!         write(*,86)mqmqa_data%ncat,(mqf%y_ik(icv),icv=1,mqmqa_data%ncat)
      endif
   endif
!--------------------------------------
! first loop over ALL endmembers
   mqmqj=0
   endmemrec=>phlista(lokph)%ordered
! This should be number of atoms for scaling G
!   dummy1=phres%abnorm(1)/rtg       this was OK before ...
   dummy1=one/rtg
! %amfu * %abnorm(1) is number of moles in the liquid
! in the test case we have 6 atoms in the liquid phase
!   dummy1=6.0D0/rtg
!   dummy1=one/(phres%abnorm(1)*rtg)
!   write(*,'(a,3(1pe14.6))')'3XQ mqmqa scaling: ',dummy1,&
!        phres%amfu,phres%abnorm(1)
! This first loop: all endmember parameters
! this can give SRO contribution and excess from SNN parameters
! or it makes it possible to calculate the G for the FNN parameters
   endmemloop1: do while(associated(endmemrec))
      mqmqj=mqmqj+1
      if(mqmqj.gt.mqmqa_data%nconst) exit endmemloop1
! We do not know if mqmqj is associated with this endmember!!
! there can be gaps in the endmember list?? 
! we must take kend from the endmember record, it is sored in %antalem
      mqendx=endmemrec%antalem
      kend=mqmqa_data%contyp(5,mqendx)
!      write(*,*)'3XQ endmemloop1A: ',mqmqj,mqendx,kend,nrealem
      if(kend.le.0) then
! Claude 2026.11.06: with several anions the G of AB/XX and AA/XY quads is
! also added to the reciprocal quads, done in mqmqa_excess2
         if(mqmqa_data%nan.ge.2) then
            endmemrec=>endmemrec%nextem
            cycle endmemloop1
         endif
! This is an SNN parameter we calculate and add SNN energy and interactions ...
!         write(*,*)'3XQ SNN endmember record found',mqmqj
         proprec=>endmemrec%propointer
         mqsnn: do while(associated(proprec))
! This loop is not really necessay, in mqmqa the only property is G at present
            typty=proprec%proptype
            if(typty.ne.1) stop '3XQ illegal typty in mqmqa model'
            ipy=1
            lokfun=proprec%degreelink(0)
            call eval_tpfun(lokfun,ceq%tpval,vals,ceq%eq_tpres)
            if(gx%bmperr.ne.0) goto 1000
!            write(*,'(a,2i3,2(1pe12.4))')'3XQ SNN endmember',mqmqj,kend,&
!                 pyq,vals(1)
!            write(*,'(a,6(1Pe12.4))')'3XQ vals1:',vals
            if(ipy.eq.1) then
               vals=vals*dummy1
! This is an SNN ordering parameter, reference state addel in second loop
            endif
! Claude 2026.11.06: use the constituent index mqendx, not the endmember
! counter mqmqj, they differ when a quad has no G parameter
            pyq=phres%yfr(mqendx)
! Should I use any factor??
!         aff=mqmqa_data%pp(1,mqmqj)
            aff=one
! NOTE the reference state contribution to this SNN added in next loop
! for all quads!!
            do itp=1,3
               phres%dgval(itp,mqendx,ipy)=phres%dgval(itp,mqendx,ipy)+vals(itp)
            enddo
! Initially ignore 2nd derivatives, d2G/dy2=1/y set by entropy calculation
! ipy is property, ipy=1 means G, ipy=2 means Curie T etc.
! %gval(1,1) is total G, %gval(2,1) is total dG/dT  etc.
            do itp=1,6
               phres%gval(itp,ipy)=phres%gval(itp,ipy)+pyq*vals(itp)
            enddo
!            write(*,210)'3XQ SRO G, dG/dqi: ',mqmqj,mqmqj,pyq,aff,&
!                 phres%gval(1,1),(phres%dgval(1,s1,1),s1=1,gz%nofc)
            proprec=>proprec%nextpr
         enddo mqsnn
!600      continue
!         write(*,*)'3XQ any excess parameters will be handled in 3rd loop'
         endmemrec=>endmemrec%nextem
         cycle endmemloop1
      endif
! This is an FNN parameter, we calculate and save the value for later use
      nrealem=nrealem+1
      proprec=>endmemrec%propointer
! Claude 2026.11.06: mqendx (fix of 2026.05.30 that was lost)
      aff=one/mqmqa_data%pp(1,mqendx)
!     write(*,'(a,3i3,1pe12.4)')'3XQ endmemloop1B: ',mqmqj,kend,nrealem,aff
      mq1: do while(associated(proprec))
         typty=proprec%proptype
         if(typty.ne.1) stop 'illegal typty in mqmqa model'
         ipy=1
         lokfun=proprec%degreelink(0)
         call eval_tpfun(lokfun,ceq%tpval,vals,ceq%eq_tpres)
         if(gx%bmperr.ne.0) goto 1000
!         write(*,'(a,i3,F7.4,3(1Pe10.2))')'3XQ refg:',mqmqj,aff,vals(1),vals(2)
! we should divide this by the aff of this pair and we will multiply this
! FNN same aff but SNN fractions linking to this pair use another aff
!        write(*,'(a,2i3,2(1pe12.4))')'3XQ FNN endmember',mqmqj,kend,&
!                pyq,vals(1)
         if(ipy.eq.1) then
            vals=vals*dummy1*aff
! save values of reference state for use with SNN parameters ??
! kend is FNN (pair) index 
            do s1=1,6
               refg(kend,s1)=vals(s1)
            enddo
         endif
! next property record (should not be any ...)
         proprec=>proprec%nextpr
         if(associated(proprec)) then
            write(*,*)'3XQ Warning: ignoring second mqmqa property recotd!'
         endif
!         write(*,200)'3XQ FNN G, dG/dqi: ',phres%gval(1,1),&
!              (phres%dgval(1,s1,1),s1=1,gz%nofc)
      enddo mq1
      endmemrec=>endmemrec%nextem
   enddo endmemloop1
!   write(*,*)'3XQ finished endmemloop1'
!--------------------------------------------------- end first endmember loop
! All endmembers with a single element in each sublattice must have a parameter
! these are counted above in endmemloop1
!   write(*,'(a,3i3)')'3XQ number of sublattice constituents and FNN: ',&
!        mqf%ns1,mqf%ns2,nrealem
   if(nrealem.ne.mqf%ns1*mqf%ns2) then
! This test is not foolproof one can enter an interaction parameter
! which creates an empty endmember record but that seems crazy
      write(*,216)mqf%ns1*mqf%ns2,nrealem
216   format('Some FNN constituents (A/X) have no parameter!, should be',&
           i3,' found only ',i3)
      gx%bmperr=4399; goto 1000
   endif
! second loop over all constutents (quads), ignore FNN endmember records
! but add reference state parameters to all SNN and reciprocal constituents
   ipy=1
   if(tch.ge.3) write(*,203)phres%yfr
203 format('3XQ adding reference to SNN endmembers',20(F8.5))
   qloop: do mqmqj=1,gz%nofc
! this is quad fraction, multiply with all FNN reference energies
      pyq=phres%yfr(mqmqj)
      zp=mqmqa_data%contyp(5,mqmqj)
      pair: if(zp.gt.0) then
! this is an FNN  pair, reference energy in refg(zp,1..6), only one y derivative
! %pp(1..4,mqmqj) is stoichiometric factor for the pair
         aff=mqmqa_data%pp(1,mqmqj)
         do itp=1,3
            phres%dgval(itp,mqmqj,ipy)=phres%dgval(itp,mqmqj,ipy)+&
                 aff*refg(zp,itp)
         enddo
! Initially ignore 2nd derivatives, d2G/dy2=1/y set by entropy calculation
         do itp=1,6
            phres%gval(itp,ipy)=phres%gval(itp,ipy)+pyq*aff*refg(zp,itp)
         enddo
         if(tch.ge.3) write(*,205)'3XQ FNN: qix, FNN, aff, pyq, fun, DG: ',&
              mqmqj,zp,aff,pyq,refg(zp,1),pyq*aff*refg(zp,1)
205      format(a,2i3,F8.5,2x,3(1pe12.4))
         if(tch.ge.3) &
          write(*,210)'3XQ FNN G:     ',mqmqj,mqmqj,pyq,aff,pyq,phres%gval(1,1)
210      format(a,2i3,2F8.5,1pe12.4,2x,6(1pe10.2))
      else
! this is an SNN with two or more AA/XX records
! For each SNN pair add the contribution to the FNN reference state
! %contyp(1..4,mqmqj) is index of FNN reference energy
         if(tch.ge.3) write(*,'(a,i3,1x,4i3,4F8.5)')'3XQ pp2: ',mqmqj,&
              (mqmqa_data%contyp(s1,mqmqj),s1=6,9),&
              (mqmqa_data%pp(s1,mqmqj),s1=1,4)
         snnloop: do s1=6,9
! zp is index to an FNN record, there can be 2 or 4 FNN records
            zp=mqmqa_data%contyp(s1,mqmqj)
            if(zp.eq.0) exit snnloop
! %pp(1..4,mqmqj) is stoichiometric factors for the pair
            aff=mqmqa_data%pp(s1-5,mqmqj)
            if(tch.ge.3) write(*,211)1,mqmqj,ipy,phres%dgval(1,mqmqj,ipy)
211         format('3XQ SNN dG/dy:',3i3,(1pe12.4))
            do itp=1,3
               phres%dgval(itp,mqmqj,ipy)=phres%dgval(itp,mqmqj,ipy)+&
                    aff*refg(zp,itp)
            enddo
            if(tch.ge.3) write(*,212)zp,mqmqj,ipy,phres%dgval(1,mqmqj,ipy),&
                 aff,aff*refg(zp,1)
212         format('3XQ SNN dG/dy reference added:',3i3,3(1pe12.4))
! Initially ignore 2nd derivatives, d2G/dy2=1/y set by entropy calculation
            if(tch.ge.3) write(*,213)s1,zp,mqmqj,ipy,pyq,aff,phres%gval(1,ipy)
213         format('3XQ SNN G ref:',4i3,2F10.5,1pe12.4)
            do itp=1,6
               phres%gval(itp,ipy)=phres%gval(itp,ipy)+pyq*aff*refg(zp,itp)
            enddo
!            write(*,214)zp,mqmqj,ipy,phres%gval(1,ipy),pyq,aff,aff*refg(zp,1)
!            write(*,214)zp,mqmqj,ipy,phres%gval(1,ipy),pyq,aff,refg(zp,1)*rtg
!            write(*,205)'3XQ SNN: qix, FNN, aff, pyq, fun, DG: ',mqmqj,zp,aff,&
!                 pyq,refg(zp,1),pyq*aff*refg(zp,1)
!                 (phres%dgval(1,s2,1),s2=1,gz%nofc)
         enddo snnloop
      endif pair
   enddo qloop
   if(tch.ge.3) write(*,*)'3XQ finished loop for endmembers'
! if this goto then excess is ignored and result correct
!   write(kou,299)
!   goto 800
!---------------------------------------------------------------------
! code below needed for excess parameters ONLY, 
! all SNN and FNN endmembers already done
! NOTE some of them may not have a reference energy parameter
! This is to allocate csumx for handling quads with small fractions.
   isumx=0
! debug output of G for check of excess
   if(mqmqxcess) then
      write(*,288)(phres%gval(itp,1),itp=1,4)
288   format(/'3XQ line 1439 before excess:'/'G, dG/dT dG/dP d2G/dT2:',&
           4(1pe14.6))
   endif
!
! Claude 2026.11.06: with several anions all excess parameters are calculated
! by mqmqa_excess2 (Thermochimica SUBQ formulation)
   if(mqmqa_data%nan.ge.2) then
      call mqmqa_excess2(lokph,phres,ceq,moded)
      goto 990
   endif
   mqmqj=0
   endmemrec=>phlista(lokph)%ordered
   endmemloop2: do while(associated(endmemrec))
      if(mqmqj.gt.0) endmemrec=>endmemrec%nextem
      mqmqj=mqmqj+1
      if(tch.ge.3) write(*,*)'3XQ endmemloop2:',&
           mqmqj,mqmqa_data%nconst,associated(endmemrec)
      if(mqmqj.gt.mqmqa_data%nconst .or. .not.associated(endmemrec)) then
         exit endmemloop2
      endif
      kend=mqmqa_data%contyp(5,mqmqj)
      if(tch.ge.3) write(*,311)mqmqj,mqmqa_data%nconst,kend,&
           associated(endmemrec%intpointer)
311   format(/'3XQ in loop for excess parameters: ',3i5,l2)
      intrec=>endmemrec%intpointer
! interaction parameters are NOT linked from SNN endmembers ?? really?
! They are stored in alphabetical order of the constituents
!      write(*,*)'3XQ Check interaction parameters 1',associated(endmemrec),&
!           associated(intrec),mqmqj,kend
! if we cycle here the results are the same as without excess parameters
!      cycle endmemloop2
!
      if(.not.associated(intrec)) then
         cycle endmemloop2
      endif 
      if(.not.btest(phlista(lokph)%status1,PHMQMQX)) then
! this is the first MQMQA implementation with correct reference energy and
! configurational entropy but very messy Toop/Kohler implementation
         goto 499
      endif
!
! THIS IS NEW EXCESS MQMQA CODE
!
!      if(mqmqxcess) then
! if parameter errors in interactions below these are the endmemberquads A/X
!         write(*,313)(mqmqa_data%emquad(iiz),iiz=1,mqmqa_data%ncat)
!      endif
!  
! mqmqj is NOT the mqmqa constituent index, it is just an endmember counter
! look for the constituent in fraction record, sublattice 1, constituent 1
! WOW !!!! it does not crash
      mqmqjy=endmemrec%fraclinks(1,1)
!
! we must find its position in the quad list      
!      write(*,314)mqmqj,mqmqjy,size(phlista(lokph)%constitlist)
!           associated(endmemrec%oendmemarr),associated(endmemrec%dendmemarr)
!      write(*,315)phlista(lokph)%constitlist
!      
      if(mqmqxcess) write(*,318)phres%gval(1,ipy),&
           (phres%dgval(1,jq,ipy),jq=1,gz%nofc)
!
!      if(calc_alldvkij) then
! calculate partial derivatives of all vk_ij etc
!         call calc_newdvkij_values(phres,ceq)
!         calc_alldvkij=.FALSE.
!      endif
!
      noofex=noofex+1
      if(mqmqxcess) write(*,*)'3XQ excess with endmember constituent: ',&
           mqmqjy,ipy
!      write(*,316)mqmqjy,ipy
      call new_mqmqa_excess(lokph,phres,intrec,mqmqjy,vals,dvals,d2vals,&
           gz,ceq,moded)
!      write(*,*)'3XQ back from new_mqmqa_excess',gx%bmperr
      if(gx%bmperr.ne.0) goto 1000
!------------- important --------------------
! vals, dvals and d2vals is the SUM OF ALL EXCESS parameters for this endmember
! gz is pointer to gtp_parcalc .... for phases with parameter permutations
!------------- important --------------------
      if(mqmqxcess) write(*,316)mqmqjy,ipy,vals(1)
316   format('3XQ endmember excess: ', 2i5,' calculated: ',1pe12.4)
! intrec is nullified inside new_mqmqa_excess
!      if(mqmqxcess) write(*,*)'3XQ back with excess from endmember ',mqmqjy,&
!           associated(endmemrec)
!      if(mqmqxcess) write(*,317)gz%nofc,vals(1),vals(2),&
!      write(*,317)gz%nofc,rtg*vals(1),rtg*vals(2),&
!           (rtg*dvals(1,jq),jq=1,gz%nofc)
!
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~      
! BIG STEP ... add vals, dvals to G and dG/dy
! what about aff?
!
! what is ipy? It is the property 1 is G, 2 is BMAGN or something else
      ipy=1
      if(mqmqxcess) write(*,318)phres%gval(1,ipy),&
           (phres%dgval(1,jq,ipy),jq=1,gz%nofc)
318   format('3XQ G & G.y: ',1pe12.4/6(1pe12.4))
! dvals(1,jq=1,gz%nofc) set here
!      write(*,3181)gz%nofc,(dvals(1,jq),jq=1,gz%nofc)
      do itp=1,6
! loop for G, G.T, G.P, G.T.T, G.T.P, G.P.P to add excess contribution
         phres%gval(itp,ipy)=phres%gval(itp,ipy)+vals(itp)
      enddo
! TEMPORARILY REMOVED SOME LOOPS
      if(mqmqder) write(*,3183)gz%nofc,(dvals(1,jq),jq=1,gz%nofc)
3183  format('3XQ dvals: ',i3,20(1pe12.4))
      do jq=1,gz%nofc
! skip loop for dG/dy, d2G/dydT, d2G/dydP, only for constituents
!         do itp=1,3   this skips 2nd derivative wrt T ??  ipy=1 is G
         if(mqmqder .and. abs(dvals(1,jq)).gt.1.0D-3) then
! this line is strange, supress it temporarily
            write(*,3182)jq,dvals(1,jq),phres%dgval(1,jq,1)
         endif
         do itp=1,3
            phres%dgval(itp,jq,ipy)=phres%dgval(itp,jq,ipy)+dvals(itp,jq)
         enddo
!         write(*,3182)jq,dvals(1,jq),phres%dgval(1,jq,1)
      enddo
3182  format('3XQ line 1567 addexcess: ',i3,2(1pe12.4))
!      
! ignore 2nd derivatives as not calculated for excess
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~      
!
!      write(*,289)(phres%gval(itp,1),itp=1,4)
      if(.not.associated(intrec)) cycle endmemloop2
!
499   continue
      if(once1) write(*,*)'3XQ line 1681 WARNING old code for MQMQAX removed'
      once1=.false.
!      stop
! removed a lot of old code below as it seemed redundant ... 
!
   enddo endmemloop2
!----------------------------------------------------- end SNN loop
!   write(*,990)'3XQ exit calc_mqmqa G:',phres%gval(1,1),&
!        (phres%dgval(1,s1,1),s1=1,gz%nofc)
!   write(*,990)'3XQ exit calc_mqmqa G:',rtg*phres%gval(1,1),rtg*vals(1)
!        (phres%dgval(1,s1,1),s1=1,gz%nofc)
! Claude 2026.10.15: the exact 2nd derivatives can be indefinite far from
! equilibrium (G not convex in the quad fractions), then Newton steps are
! useless.  If the Hessian projected on sum(y)=1 is not positive definite
! add lambda*diag(1/y) with the smallest lambda making it positive definite
990 continue
   if(moded.gt.1) call mqmqa_safe_hessian(phres,gz%nofc)
1000 continue
   return
 end subroutine calc_mqmqa

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine mqmqa_safe_hessian
!\begin{verbatim}
 subroutine mqmqa_safe_hessian(phres,nofc)
! Claude 2026.10.15: test if the Hessian H of G wrt the quad fractions is
! positive definite in the plane sum(y)=1 using a Cholesky factorization of
! Z'(H+lambda*D)Z where the columns of Z are e_i - e_n and D=diag(1/y).
! lambda is increased 0, 0.01, 0.1, 1, ... until positive definite, then
! lambda*D is added to the Hessian (Levenberg-Marquardt type modification)
   implicit none
   type(gtp_phase_varres), pointer :: phres
   integer nofc
!\end{verbatim}
   integer i,j,k,m,itry
   double precision, allocatable :: hzz(:,:),dyy(:)
   double precision sum,lambda
   logical posdef
   m=nofc-1
   if(m.lt.1) goto 1000
   allocate(hzz(m,m),dyy(nofc))
   do j=1,nofc
      dyy(j)=one/max(phres%yfr(j),1.0D-12)
   enddo
   lambda=zero
   tries: do itry=1,20
      do j=1,m
         do i=j,m
            hzz(i,j)=phres%d2gval(ixsym(i,j),1)-phres%d2gval(ixsym(i,nofc),1)&
                 -phres%d2gval(ixsym(nofc,j),1)&
                 +phres%d2gval(ixsym(nofc,nofc),1)+lambda*dyy(nofc)
            if(i.eq.j) hzz(i,j)=hzz(i,j)+lambda*dyy(j)
         enddo
      enddo
      posdef=.true.
      chol: do j=1,m
         sum=hzz(j,j)
         do k=1,j-1
            sum=sum-hzz(j,k)**2
         enddo
         if(sum.le.zero) then
            posdef=.false.
            exit chol
         endif
         hzz(j,j)=sqrt(sum)
         do i=j+1,m
            sum=hzz(i,j)
            do k=1,j-1
               sum=sum-hzz(i,k)*hzz(j,k)
            enddo
            hzz(i,j)=sum/hzz(j,j)
         enddo
      enddo chol
      if(posdef) exit tries
      if(lambda.eq.zero) then
         lambda=1.0D-2
      else
         lambda=1.0D1*lambda
      endif
   enddo tries
   if(lambda.gt.zero) then
      do j=1,nofc
         phres%d2gval(ixsym(j,j),1)=phres%d2gval(ixsym(j,j),1)+lambda*dyy(j)
      enddo
   endif
   deallocate(hzz,dyy)
1000 continue
   return
 end subroutine mqmqa_safe_hessian

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!
!
! new MQMQA excess subroutines below
! using a separate data structury for asymmetries
!
!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine new_mqmqa_excess
! called from calc_mqmqa line 1429.  CALCULATES MQMQA excess
!\begin{verbatim}
 subroutine new_mqmqa_excess(lokph,phres,intrecin,mqmqj,vals,dvals,d2vals,&
      gz,ceq,moded)
! vals(1..6) are G, dG.T, dG.P, d2G.T.T, d2G.T.P and d2G.P.P for parameter
! dvals(1,i) are first derivatives wrt fracton and 2nd wrt fraction, T or P
!     dvals(1,i) is dG.yi, dval2(2,i) is d2G.yi.T, dvals(3,i) is d2G.yi.P
! d2vals(i,j) are second derivatives to 2 fractions, IGNORED HERE
! Claude 2026.10.15: if moded>1 the 2nd derivatives wrt the quads are added
! directly to phres%d2gval(*,1), only for the quads involved in a parameter
! gz%nofc is number of fraction variables multiplied with this parameter(?)
!
! written using the gtp_allinone data structure for asymmetric excess
   implicit none
! mqmqj is index of first constituent in endmemberrecord
   integer lokph,mqmqj,moded
! Claude 2026.10.12: phres is the phase_varres record of the composition set
! calculated, previously composition set 1 was always used
   type(gtp_phase_varres), pointer :: phres
!   type(gtp_property), pointer :: lokpty
   type(gtp_parcalc) :: gz
   TYPE(gtp_mqmqa_var), pointer :: mqf
! dvals(1,x) is derivative wrt constituent x, dvals(2,x) is d2G/dTdx .....
! dvals(3,x) is derivative wrt d2G/dPdx
   double precision vals(6),dvals(3,gz%nofc)
! **** d2vals NOT USED
   double precision d2vals(gz%nofc*(gz%nofc+1)/2)
! pointer to first interaction record from an endmember
! intrecin is copied to intrec and then nullified. intrec may be updated below,
   TYPE(gtp_interaction), pointer :: intrecin,intrec,intrecfirst
   type(gtp_equilibrium_data), pointer :: ceq
!\end{verbatim}
! needed locally?
   TYPE(gtp_intstack), dimension(:), allocatable :: savedint
   TYPE(gtp_property), pointer :: proprec
   TYPE(gtp_interaction), pointer :: ternaryexcess
   logical verbose
   logical, save :: once=.true.
!
   character*120 text
! Claude 2026.10.12: for mqter debug output of each parameter
   character*256 funtext
   integer jy
   double precision :: rtg
   integer ppow,qpow,rpow,intlev,pairquad,jp
   integer, save :: proprecno=0
   integer nfr
   integer :: nex=0
   integer, dimension(:), allocatable :: ylinks,qlinks
   integer ncv,nqx,lokcs,lokfun,xq,cxq
! include ternary and d(ternary)/dT
   double precision compprod,compprod2,nomin,tpfun(6)
! calculated ternary parameters multiplied with fractions
! I am not sure which is best, should ternary include the tpfun value??
! if not it would be the same as tpfun(1..6) for the ternary parameter
!   double precision ternary(6)
! py3 is just the product of the ternary composition and derivatives
   double precision py3
! calculated ternary fraction derivatives
   double precision, allocatable :: dpy3dyi(:)
! Claude 2026.10.15: for 2nd derivatives, see ternary_factor1
   double precision tfa,tfb,tfd,gg,gg1,gg2,ggz,ggw,ggzw,azw,bzw,py3zw
   double precision, allocatable :: tfz(:,:)
! dden(q) is how often quad q is in the denominator of vk_ij and vk_ji, dsumk
! is the denominator, sup(1..nsup) are the quads involved in the parameter
! a1, a2 are d(vk_ij**ppow)/dq and d(vk_ji**qpow)/dq, pz is d(a1*a2)/dq
! fz is d(xquad*a1*a2)/dq for the quads in sup
   integer nsup,isup,jsup,zq,wq,kk
   integer, allocatable :: sup(:)
   double precision, allocatable :: dden(:),a1(:),a2(:),pz(:),fz(:)
   double precision dsumk,vk1zw,vk2zw,t1zw,t2zw,pzw,fzw,hzw
!
! composition derivatives are only relative to quads  !!!!!!!
! the composition variables for a parameters are expressions using asymmetric
! y_ik, \xi or \varkappa which depend on quads
! we have to sort out how this affects the derivatives
! dy_ik are factors for y_ik relative to quads, can be 1 or less
! dxi_ij and dxi_ji and  dvk_ij and dvk_ji are 1 or less
! All dy_ik, dxi_ij etc MUST BE MULTIPLIED WITH THE ACTUAL w_ij fractions!!!
! where w_ij are the independet qudruplet fractions
! A parameter L multiplied with vk_ij(ij) has several contributions to the
! derivatives dL(zz) = L * dvk_ij(ij,zz),zz=1,nquad
   integer zkij,nvkappa,nexrec,nooftps
   double precision term1,term2,dterm1,dterm2,dsum
! pder(nquad) is the derivative of parameter wrt to each quad ij
!   double precision pder(mqmqa_data%nquad*(mqmqa_data%nquad-1)/2
   double precision debugder(mqmqa_data%nquad)  ! for debug only
! dvkijz(1,*) are dvk_ij/dxquad and dvkijz(2,*) are dvk_ji/dxquad
   double precision dvkijz(2,mqmqa_data%nquad)
! These are short for the values of vk_ij and vk_ji
   double precision vk_ij,vk_ji
   type(gtp_allinone), pointer :: box
   type(gtp_mqmqa_binary), pointer :: bfix
! partial derivative for one parameter contribution
! FactSage Factor
!   double precision :: FSF=1.0d0
!
   character*1 ptyp1
! The previous MQMQA excess implementation arrive here
! If mqmqa_data%exlevel is zero we should return and old code will still work.
!   write(*,*)'3XQ in new_mqmqa_excess',mqmqa_data%exlevel
   if(mqmqder) write(*,*)'3XQ in new_mqmqa_excess',mqmqa_data%exlevel
   if(mqmqa_data%exlevel.eq.0) then
!      if(once) write(*,6)mqmqa_data%exlevel
      goto 1000
   endif
!--------------------------------------------------------------
! we are here because this endmember has an intercation link
!   if(mqmqxcess .and. associated(intrecin)) write(*,5)mqmqj
   if(mqmqxcess) write(*,5)mqmqj
!   write(*,5)mqmqj
5  format(/'3XQ in new_mqmqa_excess ',i3,' with intreraction record')
! initiate ylinks for this tree with the endmember fraction
   intrecfirst=>intrecin
   intrec=>intrecin
! this is needed to move to next endmemeber
   nullify(intrecin)
!
! below divide values with rtg?
   rtg=globaldata%rgas*ceq%tpval(1)
!---------------------------------
! not more than 10 interactions ....
   allocate(savedint(10))
   allocate(ylinks(10))
   allocate(qlinks(10))
! fraction indices
   ylinks=0
! this is the endmember constituent
   nfr=1
   ylinks(1)=mqmqj
! there can only a one quad with two cations (pair) in an interaction
   pairquad=0
!   ifem: do jj=1,mqmqa_data%ncat
!      if(ylinks(1).eq.mqmqa_data%emquad(jj)) goto 17
!   enddo ifem
! this quad is evidently a pair AB/X
!   pairquad=ylinks(1)
!
! THIS IS THE EXCESS CALCULATION ROUTINE WITH extensive DEBUG LISTING ADDED
!
! loop here until all excess records from this endmember calculated
! The new excess model implementation using allinone etc below
! The quad fractions and related composition variables such as
! quadfractions and asymmetrical variables  have been set by set_constitution
!
! ceq%phase_varres(lokcs)%mqmqaf%compvar(icv)%vi_ij etc
! access to composition variables
!
!   lokcs=phlista(lokph)%linktocs(1)
!   mqf=>ceq%phase_varres(lokcs)%mqmqaf
! Claude 2026.10.12: use the composition set calculated, not always set 1
   mqf=>phres%mqmqaf
!
! when we are here intrec must be associated
! All interaction records from a single endmember record will be calculated
   nexrec=0
   intlev=0
   nooftps=0
! if no parameters return zero
! otherwise vals and dvals sums up all excess parameters for this endmember
!   write(*,*)'3XQ line 2218: zero excess contribution'
!   mqmqx_deltag=0.0d0
! These values return sum of all excess parameters for this endmember
   vals=zero
! dvals has dimension dvals(3,mqmqa_data%nquad) dG/dy_i, d2G/dTdy_i, d2G/dPdy_i
   dvals=zero
   nqx=mqmqa_data%nquad
   ncv=size(mqf%compvar)
! In the array we store derivatives of the ternary factor as funtion of quads
!   if(.not.allocated) allocate(dpy3dyi(nqx))
   allocate(dpy3dyi(nqx))
   allocate(tfz(nqx,3))
   if(moded.gt.1) then
      allocate(sup(nqx),dden(nqx),a1(nqx),a2(nqx),pz(nqx),fz(nqx))
   endif
!
! summing G and partial derivatives for each separate parameter, no P derivative
   intloop: do while(associated(intrec))
!
! intrec must be associated here, nexrec just counts interaction records
      nexrec=nexrec+1
!
! there is a single set of sites, save constituent first index
! We may come back here for another interaction with same endmember
! Set ylinks to be indices of the OC fractions w_11, w_12, ... w_nn
!      write(*,88)intlev,associated(intrec%propointer),intrec%fraclink
! save name of interacting constituent even if no property
      nfr=nfr+1
      ylinks(nfr)=intrec%fraclink(1)
      proprec=>intrec%propointer
! these are used below
! loop for all property records for same set of constituents
      proplist: do while(associated(proprec))
! we have found an excess parameter !!!
! This is used also to calculate the ternay parameter!!!
         lokfun=proprec%degreelink(0)
         if(lokfun.gt.0) nooftps=nooftps+1
         call eval_tpfun(lokfun,ceq%tpval,tpfun,ceq%eq_tpres)
         if(gx%bmperr.ne.0) goto 1000
!         if(mqmqxcess) then
!            write(*,113)ptyp1,lokfun,rtg,tpfun(1),tpfun(2)
!         endif
         if(tpfun(1).eq.0.0d0) then
! skip if there is no TP function (no TPFUN used during testing)
            if(mqter) then
               call mqter_parameter_name(lokph,nfr,ylinks,proprec,text)
               call list_tpfun(lokfun,1,funtext)
               write(*,1209)trim(text),trim(funtext)
1209           format(/'3XQ mqter parameter: ',a,' ',a/&
                    '3XQ   value is zero, skipped')
            endif
            proprec=>proprec%nextpr
            nex=nex+1
            cycle proplist
         endif
! divide all parameter values with rtg!!
         tpfun=tpfun/rtg
! calculate all d(varkappa_ij)/dw_kl  ???
         nvkappa=size(mqf%compvar)
! there can be several property record for the same set of constituents
         proprecno=proprecno+1
         if(proprec%proptype.eq.34) ptyp1='G'
         if(proprec%proptype.eq.35) ptyp1='Q'
         if(proprec%proptype.eq.36) ptyp1='B'
!
!         py3=0.0D0a
         ppow=proprec%asymdata%ppow
         qpow=proprec%asymdata%qpow
         rpow=proprec%asymdata%rpow
         if(mqmqxcess) then
!         if(.true.) then
! emergency debug LIST PARAMETER to understand what the parameter it is ....
            jp=1
            text=' '
            call mqmqa_excesspar_name(lokph,nfr,ylinks,text,jp)
            text(jp-1:)=';'//ptyp1//','//char(ichar('0')+ppow)//&
                 ','//char(ichar('0')+qpow)//','//char(ichar('0')+rpow)//')'
            write(*,115)trim(text),ppow,qpow,rpow
115      format(/'3XQ param: ',a,', pqr:',3i2)
! extract the quad pointers
         endif
!
         if(mqter) then
! Claude 2026.10.12: debug output for each parameter calculated, the
! constituents with their fractions and the TP function, values below
            call mqter_parameter_name(lokph,nfr,ylinks,proprec,text)
            call list_tpfun(lokfun,1,funtext)
            write(*,1210)trim(text),trim(funtext),&
                 (trim(splista(phlista(lokph)%constitlist(ylinks(jy)))%symbol),&
                 phres%yfr(ylinks(jy)),jy=1,nfr)
1210        format(/'3XQ mqter parameter: ',a,' ',a/&
                 ('3XQ   y(',a,')=',1pe14.6,:,3x,'y(',a,')=',1pe14.6))
         endif
!         lokfun=proprec%degreelink(0)
! can xq be zero here ??????
         xq=proprec%asymdata%quad
! cxq transforms the quad index to an index in compvar (which as not diagonal)
!
! here vk_ij are used to multiply with the parameter
! where are they calculated?
         cxq=mqmqa_data%quad2compvar(xq)
         box=>mqf%compvar(cxq)
         bfix=>mqbinary(cxq)
         vk_ij=box%vk_ij
         vk_ji=box%vk_ji
!         vk_ij=mqf%compvar(cxq)%vk_ij
!         vk_ji=mqf%compvar(cxq)%vk_ji
! looking for segmentation fult after this
!         write(*,1160)xq,mqf%xquad(xq),vk_ij,vk_ji,mqf%compvar(cxq)%denominator
!------------------------------------------------------------- ternary
!         write(*,*)'3XQ segfault before terparm? NO ',nfr
         terparam: if(nfr.le.3) then
! this is not a ternary parameter, set ternary=1 as it is used as factor below
!            write(*,*)'3XQ after terperm'
            py3=1.0d0
            dpy3dyi=0.0d0
         else
! take care of a ternary parameter
            verbose=.false.
!            if(mqter) write(*,116)lokfun,rtg*tpfun(1)
116         format(/'3XQ line 1958 with a ternary parameter',i3,f12.3)
! problem, the results has changed ... skip all of this....
! locating argument for the ternary factor, is there any asymmetry?
! the mqf pointer is:   mqf=>ceq%phase_varres(lokcs)%mqmqaf, lokcs is the mqmqa
!            mqmqa_data%ncat, dparameter/dy
! this is a call which should calculate the ternary factor
! and its derivatives.  DO NOT INCLUDE TPFUN
            call ternary_factor1(mqf,cxq,py3,&
                 dpy3dyi,tfa,tfb,tfd,tfz,proprec,verbose)
            if(gx%bmperr.ne.0) goto 1000
            if(mqter) then
! py3 is the composition product of the ternary factor
               write(*,1200)cxq,box%xi_ij,box%xi_ji,py3,tpfun(1),py3*tpfun(1)
1200           format('3XQ line 1901 after tf1: ',i2,3f6.3,2(1pe15.6))
            endif
!                 
! composition dependence of a ternary parameter is the binary variables
! multiplied with ternary factor py3 and its derivatives dpy3dyi, d2py3dyidyj
! These are multiplied with the binary factors below
! debug output
         endif terparam
! segmentation fault before this write
!         write(*,*)'3XQ segfault before here?  YES',nfr
!------------------------------------------------------------- end ternary
! Maybe a scaling difference with FactSage, multiply tpfun by FSF
!         FSF=1.5D0
!         write(*,*)'3XQ Scaling with ',FSF
!         tpfun(1)=FSF*tpfun(1)
!
!--------------------------------------------------------------------
! multiply the parameter with the composition variables
! We come here for both binary and ternary parameters, for binaries
! For binaries py3=1.0 above because it is included as factor below
!         write(*,*)'3XQ segfault after terperm? NO'
         ptyp: if(ptyp1.eq.'G') then
! ppow is for varkappa_ij, qpow is for varkappa_ji, term1 and term2 used below
! vk_ij and vk_ji are (sum of quands)/(sum of quads)
            term1=1.0d0
            term2=1.0d0
! if ppow or qpow is zero the term is unity, if ppow or qpow=0 term=1.0
            if(ppow.gt.0) term1=vk_ij**ppow
            if(qpow.gt.0) term2=vk_ji**qpow
            nomin=term1*term2
! default ternary = 1.00, rtg=R*T, ternary(1) doe not include tpfun(1)
!            compprod=mqf%xquad(xq)*nomin*ternary(1)
! compprod2 used for derivatives excluding ternary fractions
            compprod2=mqf%xquad(xq)*nomin
            compprod=mqf%xquad(xq)*nomin*py3
            if(mqter) write(*,1202)compprod2,py3,compprod*tpfun(1)
1202        format('3XQ line 1937 added to vals(1): ',2f8.5,1pe13.5)
! vals(1) is the sum of all excess parameters linked from this endmember
            vals(1)=vals(1)+compprod*tpfun(1)
            if(mqter) then
! Claude 2026.10.12: debug output for each parameter calculated, the
! values of composition variables and parameter, see also format 1210
               write(*,1211)mqf%xquad(xq),vk_ij,vk_ji,py3
1211           format('3XQ   w_quad=',1pe14.6,', vk_ij=',1pe14.6,&
                    ', vk_ji=',1pe14.6,', ternary factor=',1pe14.6)
               write(*,1212)rtg*tpfun(1),compprod,rtg*compprod*tpfun(1),&
                    rtg*vals(1)
1212           format('3XQ   L=',1pe14.6,', fraction product=',1pe14.6,&
                    ', L*product=',1pe14.6/&
                    '3XQ   sum of excess from this endmember=',1pe14.6)
            endif
! vals(2) is the T derivative of the parameter
            vals(2)=vals(2)+compprod*tpfun(2)
!
            if(xq.gt.0) then
! list value of excess parameter
!               if(mqmqxcess) then
! list 2 indices, 2 powers, 3 constitutions, tpfun, constituents*tpfun, vals
! see also debug listing at 2570, I am not sure this is OK with the comment line
!                  write(*,991)xq,nexrec,ppow,qpow,&
!                       mqf%xquad(xq),vk_ij,vk_ji,&
!                       mqf%xquad(xq),term1,term2,&
!                       rtg*tpfun(1),compprod*tpfun(1),vals(1)
!               endif
            else
               write(*,*)'3XQ no quad index!'
               stop
            endif
!            write(*,888)lokfun,xq,mqf%xquad(xq),nomin,ternary(1),tpfun(1)
!888         format('3XQ line 2517 ',2i4,4(1pe14.6))
!--------------------------------------------------------------------
! BEGIN calculate partial derivatives wrt to fractions
! any quad can be involved in compvar(cxq)%vk_ij
! For ternary parameters some additional derivatives
            if(mqmqder) then
               write(*,992)xq,cxq,mqbinary(cxq)%cat1,mqbinary(cxq)%cat2
992            format('3XQ derivatives of quad: ',i2,', and vk_ij and vk_ji: ',&
                    i3,2x,2i3)
               write(*,*)'3XQ calling dvkij_dzijkl for varkappa: ',cxq
            endif
! 
! cxq is varkappa involved with this parameter
! calculate all partial derivatives of this wrt nqx quad fractions
! The vk_ij/vk_ji are used for several parameters and their derivatives
! should calculated only once
! dvkijz(1, 1..nqx) are derivatives of vk_ij: dvk_ij/dxz
! dvkijz(2, 1..nqx) are derivatives of vk_ji: dvk_ji/dxz
! Claude 2026.10.12: calculate the derivatives only for the first parameter
! using this box after new fractions, save them in the box for the others
            if(.not.box%dvkdone) then
               call dvkij_dzijk(mqf,cxq,dvkijz)
               if(gx%bmperr.ne.0) goto 1000
               if(.not.allocated(box%dvk_ij)) then
                  allocate(box%dvk_ij(nqx))
                  allocate(box%dvk_ji(nqx))
               endif
               box%dvk_ij=dvkijz(1,:)
               box%dvk_ji=dvkijz(2,:)
               box%dvkdone=.true.
            else
               dvkijz(1,:)=box%dvk_ij
               dvkijz(2,:)=box%dvk_ji
            endif
!
! loop for derivatives of parameter for all quads
            zkijloop: do zkij=1,nqx
!
! EG = xq * (vk_ij**pp) * (vk_ji**qq) * param
! for ternary parameters:
! EG = py3 * xq * (vk_ij**pp) * (vk_ji**qq) *param
!
! dEG/dxz = (xq * pp*(vk_ij**(pp-1))*dvk_ij/dxz * (vk_ji**qq)) * param +
!           (xq * (vk_ij**pp) * qq*(vk_ji**(qq-1))*dvk_ji/dxz) * param +
!           (dxq/dxz * (vk_ij**pp) * (vk_ji**qq)) * param 
! for ternary parameters:
! dEG/dxz = py3 * (xq * pp*(vk_ij**(pp-1))*dvk_ij/dxz * (vk_ji**qq)) * param +
!           py3 * (xq * (vk_ij**pp) * qq*(vk_ji**(qq-1))*dvk_ji/dxz) * param +
!           py3 * (dxq/dxz * (vk_ij**pp) * (vk_ji**qq)) * param +
!           dpy3dyi * (xq * (vk_ij**pp) * (vk_ji**qq-1) * param
!
! Claude 2026.09.28: vk_ij**0 is 1.0, its derivative is zero
               if(ppow.eq.0) then
                  dterm1=zero
               elseif(ppow.eq.1) then
                  dterm1=dvkijz(1,zkij) * term2
               else
                  dterm1=ppow*vk_ij**(ppow-1)*dvkijz(1,zkij)*term2
               endif
! dvkijz(1,zkij) is dvk_ij/dxz and 
! dvkijz(2,zkij) is dvk_ji/dxz
               if(qpow.eq.0) then
                  dterm2=zero
               elseif(qpow.eq.1) then
                  dterm2=term1*dvkijz(2,zkij)
               else
                  dterm2=term1*qpow*vk_ji**(qpow-1)*dvkijz(2,zkij)
               endif
               if(zkij.eq.xq) then
                  dsum=(dterm1+dterm2)*mqf%xquad(xq)+term1*term2
               else
                  dsum=(dterm1+dterm2)*mqf%xquad(xq)
               endif
! dvkijz are the derivatives of EG with respect to xqz
! dvals(1,...) is dG/dy, 
! for binary parameters dpy3dyi(..) = 0.0, for ternary compprod2 exclude py3
               dvals(1,zkij)=dvals(1,zkij)+&
                    (dsum*py3 + dpy3dyi(zkij)*compprod2)*tpfun(1)
! dvals(2,...) is d2G/dydT, dvals(3,...) is d2G/dydP
               dvals(2,zkij)=dvals(2,zkij)+&
                    (dsum*py3 + dpy3dyi(zkij)*compprod2)*tpfun(2)
! this is just for debug output below
               debugder(zkij)=dsum
            enddo zkijloop
!
! Claude 2026.10.15: 2nd derivatives of xquad(xq)*vk_ij**p*vk_ji**q*py3
! vk_ij=N_ij/D, vk_ji=N_ji/D with N and D sums of quads, thus
! d2vk/dz dw = -(dvk/dz*dden(w)+dvk/dw*dden(z))/D
! py3=a*(1-b)**(r-1), a and b are Y/D with Y and D linear in the quads
            secder: if(moded.gt.1) then
               dden(1:nqx)=zero
               dsumk=zero
               do kk=1,size(bfix%ivk_ij)
                  dden(bfix%ivk_ij(kk))=dden(bfix%ivk_ij(kk))+one
                  dsumk=dsumk+mqf%xquad(bfix%ivk_ij(kk))
               enddo
               do kk=1,size(bfix%jvk_ji)
                  dden(bfix%jvk_ji(kk))=dden(bfix%jvk_ji(kk))+one
                  dsumk=dsumk+mqf%xquad(bfix%jvk_ji(kk))
               enddo
               do kk=1,size(bfix%kvk_ijk)
                  dden(bfix%kvk_ijk(kk))=dden(bfix%kvk_ijk(kk))+one
                  dsumk=dsumk+mqf%xquad(bfix%kvk_ijk(kk))
               enddo
               if(dsumk.eq.zero) dsumk=one
! the quads involved in this parameter
               nsup=0
               do zq=1,nqx
                  if(zq.eq.xq .or. dden(zq).ne.zero .or. &
                       dvkijz(1,zq).ne.zero .or. dvkijz(2,zq).ne.zero) then
                     nsup=nsup+1; sup(nsup)=zq
                  elseif(nfr.gt.3) then
                     if(tfz(zq,1).ne.zero .or. tfz(zq,2).ne.zero .or. &
                          tfz(zq,3).ne.zero) then
                        nsup=nsup+1; sup(nsup)=zq
                     endif
                  endif
               enddo
               do isup=1,nsup
                  zq=sup(isup)
                  a1(isup)=zero
                  if(ppow.gt.0) a1(isup)=ppow*vk_ij**(ppow-1)*dvkijz(1,zq)
                  a2(isup)=zero
                  if(qpow.gt.0) a2(isup)=qpow*vk_ji**(qpow-1)*dvkijz(2,zq)
                  pz(isup)=a1(isup)*term2+term1*a2(isup)
                  fz(isup)=mqf%xquad(xq)*pz(isup)
                  if(zq.eq.xq) fz(isup)=fz(isup)+term1*term2
               enddo
               if(nfr.gt.3) then
! gg=(1-b)**(r-1), gg1 and gg2 are factors in its 1st and 2nd derivatives
                  gg=one; gg1=zero; gg2=zero
                  if(rpow.gt.1) then
                     gg=(one-tfb)**(rpow-1)
                     gg1=(rpow-1)*(one-tfb)**(rpow-2)
                     if(rpow.gt.2) gg2=(rpow-1)*(rpow-2)*(one-tfb)**(rpow-3)
                  endif
               endif
               do isup=1,nsup
                  zq=sup(isup)
                  do jsup=isup,nsup
                     wq=sup(jsup)
                     vk1zw=-(dvkijz(1,zq)*dden(wq)+dvkijz(1,wq)*dden(zq))/dsumk
                     vk2zw=-(dvkijz(2,zq)*dden(wq)+dvkijz(2,wq)*dden(zq))/dsumk
                     t1zw=zero
                     if(ppow.gt.0) t1zw=ppow*vk_ij**(ppow-1)*vk1zw
                     if(ppow.gt.1) t1zw=t1zw+ppow*(ppow-1)*vk_ij**(ppow-2)*&
                          dvkijz(1,zq)*dvkijz(1,wq)
                     t2zw=zero
                     if(qpow.gt.0) t2zw=qpow*vk_ji**(qpow-1)*vk2zw
                     if(qpow.gt.1) t2zw=t2zw+qpow*(qpow-1)*vk_ji**(qpow-2)*&
                          dvkijz(2,zq)*dvkijz(2,wq)
                     pzw=t1zw*term2+a1(isup)*a2(jsup)+a1(jsup)*a2(isup)+&
                          term1*t2zw
                     fzw=mqf%xquad(xq)*pzw
                     if(zq.eq.xq) fzw=fzw+pz(jsup)
                     if(wq.eq.xq) fzw=fzw+pz(isup)
                     if(nfr.gt.3) then
! 2nd derivative of the ternary factor py3=a*gg
                        azw=-(tfz(zq,1)*tfz(wq,3)+tfz(wq,1)*tfz(zq,3))/tfd
                        bzw=-(tfz(zq,2)*tfz(wq,3)+tfz(wq,2)*tfz(zq,3))/tfd
                        ggz=-gg1*tfz(zq,2)
                        ggw=-gg1*tfz(wq,2)
                        ggzw=gg2*tfz(zq,2)*tfz(wq,2)-gg1*bzw
                        py3zw=azw*gg+tfz(zq,1)*ggw+tfz(wq,1)*ggz+tfa*ggzw
                        hzw=fzw*py3+fz(isup)*dpy3dyi(wq)+fz(jsup)*dpy3dyi(zq)+&
                             compprod2*py3zw
                     else
                        hzw=fzw
                     endif
                     phres%d2gval(ixsym(zq,wq),1)=phres%d2gval(ixsym(zq,wq),1)+&
                          hzw*tpfun(1)
                  enddo
               enddo
            endif secder
! This ends the calculation of a BINARY parameter and its derivatives
!
! For the minimizer one has to calculate the derivatives wrt all quads, w_ij
! In OC I developed a very nice data structure to handle derivatives as each
! excess parameter in the structure added just one more fraction variable.
!
! In the MQMQA model there can be a large number of composition variables
! involved for each parameter.  A binary is w_ij*vk_ij*vk_ji (x_ij is the quad)
! where vk_ij and vk_ji can be dependent on almost all quad fractions due
! to asymmetries or other model features.  
! I got totally lost in this mess and I now try to be very careful handling
! the calculation of G and its derivatives wrt fractions and T
!
! vals and dvals summed for all excess parameters and added to G and dG/dy
! vals(1) is the parameter, vals(2) its derivative wrt T.
! vals(1) = vals(1) + fraction_product * parameter
! vals(2) = vals(2) + fraction_product * d(parameter)/dT
! dvals(1,yi) = dvals(1,yi) + d(fractions)/dyi * parameter
! dvals(2,yi) = dvals(2,y1) + d(fractions)/dyi * d(parameter)dT
! 2nd derivatives are added to phres%d2gval (Claude 2026.10.15)
!
! partial derivative of G end >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
            if(mqmqder) write(*,122)(dvals(1,zkij),zkij=1,nqx)
122         format('3XQ dEG/dxz ',20(1pe11.3))
! end of code handling 'G' parameters
         elseif(ptyp1.eq.'Q') then
!
            write(*,*)'3XQ the Q parameter not implemented yet',ptyp1
            stop
         else
            write(*,*)'3XQ the B parameter not implemented: ',ptyp1
            stop
         endif ptyp
!
         if(mqmqxcess) write(*,*)'3XQ end of a parameter: ',ptyp1,lokfun,nexrec
!
! Jump to here to skip influence of ternary_factor1
!         if(mqmqxcess .and. associated(proprec)) write(*,96)' more ',vals(1)
!         if(associated(proprec)) write(*,96)' more ',vals(1)
!96       format('3XQ ',a,' Current Excess G: ',1pe12.4)
         proprec=>proprec%nextpr
         nex=nex+1
      enddo proplist
!
! we have calculated all property records for one excess parameter
! there can be several ternary and binary parameters
!
      ternaryexcess=>intrec%highlink
! In principle all mqmqa parameters are "ternary" or higher
!      write(*,811)associated(ternaryexcess)
!811   format('3XQ is there a link to higher excess?',l2)
!
      push_ornext: if(associated(intrec%highlink)) then
! go to  higher level of interaction but save link to next for other parameters
         intlev=intlev+1
!         write(*,*)'3XQ line 2425 higher excess level ',intlev
         if(associated(intrec%nextlink)) then
            if(mqmqxcess) write(*,97)intlev,intrec%nextlink%fraclink
97          format('3XQ saved nextlink at intlev: ',2i3)
            if(intlev.gt.9) then
               write(*,*)'Interaction level record overflow',intlev
               gx%bmperr=4399; goto 1000
            endif
            savedint(intlev)%saved=>intrec%nextlink
         else
            nullify(savedint(intlev)%saved)
         endif
         intrec=>intrec%highlink
         if(once) then
!            write(*,98)associated(intrec)
98          format('3XQ line 2439 wow, a ternary parameter ',l2)
            once=.false.
         endif
! for ternary parameters we just cycle intloop with one more constituent
      else
         if(mqmqxcess) write(*,*)'3XQ any more excess on level?',intlev,nexrec
         intrec=>intrec%nextlink
! too many constituents ...
         nfr=nfr-1
         pop: do while(.not.associated(intrec))
!            write(*,*)'3XQ pop stack',intlev,nfr
            if(intlev.gt.0) then
               intrec=>savedint(intlev)%saved
               intlev=intlev-1
               nfr=nfr-1
            else
               exit intloop
            endif
!            if(associated(intrec)) &
!                 write(*,*)'3XQ take nextlink ',intrec%fraclink(1)
         enddo pop
         if(.not.associated(intrec)) exit intloop
! why cycle?
!         cycle intloop
      endif push_ornext
   enddo intloop
!
!------------ return to next endmember
1000  continue
   if(mqmqxcess) then
      if(associated(intrecfirst)) then
         proprec=>intrecfirst%propointer
         write(*,1001)nexrec,vals(1) ! ,(dvals(1,mm),mm=1,mqmqa_data%nquad)
1001     format('3XQ exit new_mqmqa_excess, excess records: ',i5,2x,1pe12.4)
      endif
   endif
!   write(*,1099)vals(1),nexrec,nooftps
!   if(mqmqxcess) write(*,1099)vals(1),nexrec,nooftps
   return
 end subroutine new_mqmqa_excess

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine dvkij_dzijk
!\begin{verbatim}
 subroutine dvkij_dzijk(mqf,cxq,dvkijk)
! calculates all partial derivatives of a parameter multiplied with
!          xquad * varkappa**ppow * varkappa**qpow
   implicit none
!   type(gtp_phase_varres), pointer :: phres
   type(gtp_mqmqa_var), pointer :: mqf
   type(gtp_allinone), pointer :: box
   type(gtp_mqmqa_binary), pointer :: bfix
   integer cxq
! there are mqmqa_data%nquad variable and derivatives 
   double precision dvkijk(2,mqmqa_data%nquad)
! cxq is the varkappa index
! dvkijk is the the 2D array with derivatives of vk_ij and vk_ji with respect
! to all quad fractions.  Many of them will be zero
!\end{verbatim}
!
! The independent variables ar w_ij
! A parameter is multiplied with 3 factors: w_ij * vk_ij**p * vk_ji**q
! where vk_ij and vk_ji are:
!
!          \sum_kl ivk_kl * w_kl
! vk_ij = ------------------------
!                denom
!          \sum_kl jvk_kl * w_kl
! vk_ji = ------------------------
!                denom
!
! denom = vk_ij+vk_ji+extra
!
! and p and q are integers which can be 0 or positive
!
! the values of w_ij are xquad(1..n),  n is the number of independent fractions
!
! In the mqf%box(1..m) where m=n*(n-1)/2        3*2/2 =3, 4*3/2=6
!
! there is arrays box%ivk(a), ivk_ij(a), jvk_ji(b) and kvk_ijk(c) (denom above)
! with the coefficients to calculate vk_ij, vk_ji and denom.
! It can be a single value or several
! This routine should calculate the derivatives of the 3 factors
! with respecet to all independent and return them in dvijk

! Looking for errors in ternaries, suspect missing derivative wrt
! derivatives of quad fraction in denominator _kvk not included !!!???
! df/dx = -nominator/denominator**2 = -g/h**2
!
   integer ijkl,vkix,kk,mxq,cat1,cat2
   double precision sumi, sumj, sumk
   logical dksum
!   integer, allocatable :: qdone(:)
!   integer, allocatable :: indenom
   integer denomx
!
! derivative of a quotient  d(g/h) = 1/h*dg/dx - (g/h**2)*dh/dx =
!                                     (h*dg/dx - g*dh/dx)/h**2
! dgij=0 if no derivative of vkij
! dgji=0 if no derivative of vkji
! dijk=0 if no derivative of kvkall ?
! NOTE both vkij and vkji has the same denominator, specified by kvkijk !!!
!
! This routine calculates both d(vk_ij)/dx and d(vk_ji)/dx   
! with respect to all quadrupole fractions
! the logicals mqmqder are for debugging
! 
   dvkijk=0.0d0
!
   mxq=mqmqa_data%nquad
   box=>mqf%compvar(cxq)
   bfix=>mqbinary(cxq)
   denomx=size(bfix%all_ijk)
   cat1=bfix%cat1
   cat2=bfix%cat2
! initiate done with all quad indices
!   allocate(qdone(denomx))
!   qdone=mqf%compvar(cxq)%all_ijk
!   write(*,7)size(dvkijk),qdone
!   write(*,8)dvkijk
!
! set all partical derivatives to zero as default return
   if(mqmqder) then
      write(*,*)'3XQ *** entering dvkij_dzijkl',cxq,mxq
!      write(*,*)'3XQ in dvkij_dzijkl',cxq,mxq
!      write(*,10)mqf%compvar(cxq)%ivk_ij
!      write(*,20)mqf%compvar(cxq)%jvk_ji
!      write(*,30)mqf%compvar(cxq)%kvk_ijk
!      write(*,30)mqf%compvar(cxq)%all_ijk
      write(*,10)bfix%ivk_ij
      write(*,20)bfix%jvk_ji
      write(*,30)bfix%kvk_ijk
      write(*,40)bfix%all_ijk
10    format('3XQ ivk_ij: ',10i3)
20    format('3XQ jvk_ji: ',10i3)
30    format('3XQ kvk_ijk:',10i3)
40    format('3XQ kvk_all:',10i3)
   endif
! initiate all partial derivaties to zero
   dksum=.true.
   sumi=zero
   sumj=zero
!
!   vk_ij = \sum_i xquad(ivk_ij) / (\sum_k xquad(kvk_ijk)+\sum_k xquad(ivk_ij))
!   vk_ji = \sum_i xquad(jvk_ji) / (\sum_k xquad(kvk_ijk)+\sum_k xquad(jvk_ji))
!
! This routine calculates derivatives of variables vk_ij does not depend on!
!
!   quadloop: do ijkl=1,mxq
! The loop for ksum needed only once ....................
!      do_dksum: if(dksum) then
! if derivative of sum_k xquad(kvk_ijk), if zero all derivatives zero
! the sumk include sum of all fractions in \sum_i and \sum_j
!         sumk=zero
! derivative of denominator is zero or one
!         dgij=0
!         dgji=0
!         dijk=0
!         skip=.true.
!
   sumk=0.0d0
   denominator: do kk=1,size(bfix%all_ijk)
! a quad fraction term can only apper once
      vkix=bfix%all_ijk(kk)
      sumk=sumk+mqf%xquad(vkix)
! listing of derivative calculations
! 3XQ kloop for mqf%compvar( 1)%all_ijk( 1)    1 sum  3.5933E-02 1 1 1
! 3XQ kloop for mqf%compvar( 1)%all_ijk( 2)    1 sum  6.7187E-01 1 3 1
! 3XQ kloop for mqf%compvar( 1)%all_ijk( 3)    1 sum  1.0000E+00 1 2 1
! 3XQ iloop for mqf%compvar( 1)%ivk_ij( 1)     1 sum  3.5933E-02 1 1 1
! 3XQ jloop for mqf%compvar( 1)%jvk_ji( 1)     1 sum  6.3593E-01 0 3 1
! 3XQ dvk:   1 1 0  3.5933E-02  6.3593E-01  1.0000E+00    9.6407E-01 -6.3593E-01
! 3XQ kloop for mqf%compvar( 1)%all_ijk( 1)    2 sum  3.5933E-02 1 1 1
!                                   1   2      3          4  
!      if(mqmqder) write(*,50)'k',cxq, ')%all_ijk(', kk,') ',&
!           ijkl,'k',sumk,1,vkix,ijkl
!                 5    6   7   8  9    10
!
!                         1                          2  3   4 
!50          format('3XQ ',a,'loop for mqf%compvar(',i2, a, i2,a,&
!                 i4,' sum',a,': ',1pe12.4,2x,3i2)
!                 5        6       7      8-10
!  mqf%compvar(cxq)%all_ijk(kk),ijkl,  sumk         
!
!               skip=.false.
!               write(*,*)'3XQ ********* ',kk,vkix,ijkl
!               dijk=1
!            endif
   enddo denominator
!   write(*,51)size(box%all_ijk),sumk,box%all_ijk
   
! if sumk is zero there are no derivatives with respect to this quad
! this is not an error, just a message
!         write(*,54)cxq,ijkl
!54       format('3XQ vk(',i2,') does not depend on quad ',i2)
!
! below only if the vk_ij and vk_ji do not depend on ijkl
!
! The loop above summed all fraction variables of denominator, needed below
! We have to take care of the nominators if varkappa_ij and varkappa_ji      
!      sumi=zero
!
   sumi=0.0d0
   nominator1: do kk=1,size(bfix%ivk_ij)
!      dgij=0
      vkix=bfix%ivk_ij(kk)
      sumi=sumi+mqf%xquad(vkix)
!         if(mqf%compvar(cxq)%ivk_ij(kk).eq.ijkl) then 
!         if(box%ivk_ij(kk).eq.ijkl) then
!         if(vkix.eq.ijkl) then
!            dgij=1
!         endif
!                                1   2      3          4  
!      if(mqmqder) write(*,50)'i',cxq, ')%vk_ij(', kk,')   ',&
!           ijkl,'i',sumi,1,vkix,ijkl
!              5    6   7   8  9    10
   enddo nominator1
!   write(*,55)size(box%ivk_ij),sumi,box%ivk_ij
!
! note sumi and/or sumj can be zero
!
   sumj=0.0d0
   nominator2: do kk=1,size(bfix%jvk_ji)
!      dgji=0
      vkix=bfix%jvk_ji(kk)
      sumj=sumj+mqf%xquad(vkix)
!         if(mqf%compvar(cxq)%jvk_ji(kk).eq.ijkl) then
!         if(box%jvk_ji(kk).eq.ijkl) then
!         if(vkix.eq.ijkl) then
!            dgji=1
!         endif
!                                1   2      3          4  
!         if(mqmqder) write(*,50)'j',cxq, ')%vk_ji(', kk,')   ',&
!              ijkl,'j',sumj,1,vkix,ijkl
!              5    6   7   8  9    10
   enddo nominator2
!   write(*,56)size(box%jvk_ji),sumj,box%jvk_ji
!
! derivative of a quotient  d(g/h) = (1/h)*dg/dx - (g/h**2)*dh/dx = 
!              = (h*dg/dx - g*dh/dx)/h**2
!
! the derivarive value g=sumi/sumk; h=sumj/sumk;  di and dj can be zero  
! the derivarive value dj*sumi-di*sumj
! 
! Claude 2026.09.27: box%all_ijk is not updated by loop_all_ternaries when
! there are asymmetries, use the same denominator as varkappa1:
! sum of ivk_ij, jvk_ji and kvk_ijk
   sumk=sumi+sumj
   do kk=1,size(bfix%kvk_ijk)
      sumk=sumk+mqf%xquad(bfix%kvk_ijk(kk))
   enddo
   if(sumk.eq.zero) then
      write(*,*)'3XQ line 2691, division by zero, check source code!!!'
      sumk=1.0d0
   endif
! d(vk_ij)/dw_q = (n_ij(q) - vk_ij*n_den(q))/sumk where n_ij(q) is how often
! x_q is in ivk_ij and n_den(q) how often it is in ivk_ij+jvk_ji+kvk_ijk
! Accumulate with += so a quad occurring several times is handled correctly
   do kk=1,size(bfix%ivk_ij)
      ijkl=bfix%ivk_ij(kk)
      dvkijk(1,ijkl)=dvkijk(1,ijkl)+1.0d0/sumk-sumi/sumk**2
      dvkijk(2,ijkl)=dvkijk(2,ijkl)-sumj/sumk**2
   enddo
   do kk=1,size(bfix%jvk_ji)
      ijkl=bfix%jvk_ji(kk)
      dvkijk(1,ijkl)=dvkijk(1,ijkl)-sumi/sumk**2
      dvkijk(2,ijkl)=dvkijk(2,ijkl)+1.0d0/sumk-sumj/sumk**2
   enddo
   do kk=1,size(bfix%kvk_ijk)
      ijkl=bfix%kvk_ijk(kk)
      dvkijk(1,ijkl)=dvkijk(1,ijkl)-sumi/sumk**2
      dvkijk(2,ijkl)=dvkijk(2,ijkl)-sumj/sumk**2
   enddo
   if(mqmqder) then
      write(*,70)ijkl,sumi,sumj,sumk,&
           dvkijk(1,ijkl),dvkijk(2,ijkl)
70    format('3XQ dvk2: ',i2,3(1pe12.4),1x,2(1pe12.4))
   endif
!---------------------------------------------------------
! return derivatives of dvarkappa(ceq)/dxquad for all quads
!
   if(mqmqder) then
      write(*,1090)cat1,cat2,(dvkijk(1,ijkl),ijkl=1,mxq)
      write(*,1090)cat2,cat1,(dvkijk(2,ijkl),ijkl=1,mxq)
1090    format('3XQ dvk(',i1,',',i1,')/dq: ',20(1pe10.2))
      write(*,*)'3XQ *** exit dvkij_dzijk'
   endif
   return
 end subroutine dvkij_dzijk

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine mqmqa_excesspar_name
!\begin{verbatim}
 subroutine mqmqa_excesspar_name(lokph,nfr,ylinks,text,jp)
!
   integer lokph,nfr
   integer ylinks(*),jp
   character text*(*)
! write the set of constituents, complex as ylinks are quadindex
! and ylinks are constiuent order (which may be the same but not always)
!\end{verbatim}
   integer jj
   character*24, dimension(10) :: const
! strange intlev is 1 here, it is 0 in calling routine ... only endmember quad
!   write(*,10)nfr,(ylinks(ii),ii=1,nfr)
!10 format('3XQ *** no of const: ',i2,', ylinks: ',10i3)
!   write(*,20)phlista(lokph)%constitlist
!20 format('3XQ *** phase const: ',25i3)
! phlista(lokph)%constitlist is index in splista <<<<<<<<<<<<<<<
!   write(*,30)trim(splista(phlista(lokph)%constitlist(1))%symbol)
!30 format('3XQ *** phase const names: ',a)
!
! A useful excersize to remember how data in OC are stored!!!
!
   text='G(MSCL,'; jp=8
   do jj=1,nfr
    text(jp:)=trim(splista(phlista(lokph)%constitlist(ylinks(jj)))%symbol)//','
    jp=len_trim(text)+1
   enddo
!   write(*,40)(trim(splista(phlista(lokph)%constitlist(ylinks(jj)))%symbol),&
!        jj=1,intlev)
!        trim(splista(phlista(lokph)%constitlist(ylinks(3)))%symbol)
!40 format('3XQ *** phase const name: ',10(a,','))
!
   return
 end subroutine mqmqa_excesspar_name

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine mqter_parameter_name
!\begin{verbatim}
 subroutine mqter_parameter_name(lokph,nfr,ylinks,proprec,text)
! Claude 2026.10.12: the name of an MQMQA excess parameter with its powers
! for the mqter debug output in new_mqmqa_excess, for example
! G(MSCL,K/CL-Q01,KLI/CL-Q04,LI/CL-Q02;G,1,0) or ;G,0,0,2) for a ternary
   implicit none
   integer lokph,nfr,ylinks(*)
   type(gtp_property), pointer :: proprec
   character text*(*)
!\end{verbatim}
   integer jp
   character*1 ptyp1
   ptyp1='?'
   if(proprec%proptype.eq.34) ptyp1='G'
   if(proprec%proptype.eq.35) ptyp1='Q'
   if(proprec%proptype.eq.36) ptyp1='B'
   jp=1
   text=' '
   call mqmqa_excesspar_name(lokph,nfr,ylinks,text,jp)
   text(jp-1:)=';'//ptyp1//','//char(ichar('0')+proprec%asymdata%ppow)//&
        ','//char(ichar('0')+proprec%asymdata%qpow)
   jp=len_trim(text)+1
   if(nfr.gt.3) then
      text(jp:)=','//char(ichar('0')+proprec%asymdata%rpow)
      jp=jp+2
   endif
   text(jp:)=')'
   return
 end subroutine mqter_parameter_name

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine mqmqa_add_tersys_link
!\begin{verbatim}
 subroutine mqmqa_add_tersys_link(mqconst,tersyslink,cation)
!
! called from gtp3B when entering an excess parameter for MQMQA
! if it is a ternary add a link to the tersys array
   implicit none
! consts are indices of the all constituents for this interaction
   integer mqconst(*),tersyslink,cation
!   type(gtp_property), pointer :: proprec
!\end{verbatim}
!
   integer t1,nc,catm(2),cat3(3),ff,mm,pp,zz,bcat1,bcat2,tcat
! mqconst(1) is the number of constituents, mqcost(2,...,n+1) are quad indices
! Claude 2026.10.11: mqconst now includes the endmember, a ternary has 4 quads
   t1=mqconst(1)
   tersyslink=0
! if t1 less than 4 this is not a ternary parameter
   if(t1.lt.4) goto 1000
   if(t1.gt.4) then
      write(*,3)t1
3     format('3XQ illegal excess with too many constituents ',i3)
      gx%bmperr=4499; goto 1000
      goto 1000
   endif
!
!   write(*,4)mqconst(1),mqconst(2),mqconst(3),mqconst(4)
!4  format('3XQ mqconst: ',i3,5x,3i3)
!   write(*,5)mqmqa_data%emquad
!5  format('3XQ ternary emquads: ',10i3)
! typically 2 quads will be single cation and the third a mixed one
! convert emquads to cations
! IT IS IMPORTANT TO KNOW WHICH CATION IS NOT PART OF THE MIXED QUAD
   ff=0
   cat3=0
   bcat1=0
   getcats: do mm=1,t1
! note mqconst(1) is the number of constitents
      call quad2cat(mqconst(mm+1),nc,catm)
      if(nc.eq.2) then
         if(bcat1.eq.0) then
            bcat1=catm(1)
            bcat2=catm(2)
         else
            write(*,44)
44          format('3XQ two mixed quads in a ternary parameter')
            gx%bmperr=4499; goto 1000
         endif
      endif
      both: do zz=1,nc
         known: do pp=1,ff
            if(catm(zz).eq.cat3(pp)) goto 50
         enddo known
! this is a new cation
         if(ff.gt.3) then
            write(*,*)'3XQ too many cations:',cat3,ff
            stop
         endif
         ff=ff+1
         cat3(ff)=catm(zz)
50       continue
      enddo both
   enddo getcats
!
!   write(*,60)cat3
!60 format('3B cations in the ternary parameter: ',3i3)
! make sure cations are in increasing order
   if(cat3(2).lt.cat3(1)) then
      mm=cat3(1); cat3(1)=cat3(2); cat3(2)=mm
   endif
! 1 3 2 -> 1 3 2    or      3 2 1 -> 2 3 1 
   if(cat3(3).lt.cat3(2)) then
      mm=cat3(2); cat3(2)=cat3(3); cat3(3)=mm
   endif
! 1 3 2 -> 1 2 3    or     2 3 1 -> 2 1 3
   if(cat3(2).lt.cat3(1)) then
      mm=cat3(1); cat3(1)=cat3(2); cat3(2)=mm
   endif
! no change         or      2 1 3 > 1 2 3
!-----------------------------------------
! find which ternary it is
   eloop: do t1=1,size(tersys)
      if(tersys(t1)%el(1).eq.cat3(1)) then
         if(tersys(t1)%el(2).eq.cat3(2)) then
            if(tersys(t1)%el(3).eq.cat3(3)) goto 70
         endif
      endif
   enddo eloop
!
   write(*,*)'3XQ ternary with unknown cations',cat3
   gx%bmperr=4499; goto 1000
!
70 continue
!   write(*,71)t1,cat3
!71 format('3XQ the ternary ',i2,' found for ',3i3)
   
!   write(*,80)cat3
!80 format('3XQ ternary cations: ',3i3)
!   write(*,5)'3XQ cat2el: ',mqmqa_data%cat2el element index of cation
!   write(*,5)'3XQ elan2cat: ',mqmqa_data%el2ancat anion negative
!   write(*,5)'3XQ sp2cat: ',mqmqa_data%sp2cat   ??
!
!   write(*,10)lokph,(mqconst(nc+1),nc=1,t1)
!10 format('3XQ Adding tersys link: ',i3,5x,10i3)
! we have to convert from constituent indices to cations ... 
! miss a way to convert like this ... maybe forgotten how to get it?
!   1  2  3  4 | 5  6  7 | 8  9 10          .... for 4 cations
!   1  1  1  1 | 2  2  2 | 3  3  4           emquad is 1..4
!   1  2  3  4 | 2  3  4 | 3  4  4
!   
! there is now a subroutine quad2cat(quad,nc,cats) to convert a quad constituent
! into its cations.  If nc=2 cats(1) is one cation and cats(2) the second
!
! debug output
!   do ff=1,size(tersys)
!      write(*,100)ff,tersys(ff)%el,tersys(ff)%emquad,tersys(ff)%asymm,&
!           tersys(ff)%isasym,tersys(ff)%binsys
!100   format('3XQ tersys: ',i2,2x,3i3,2x,3i3,' "',a,'" ',3i3,2x,3i3)
!   enddo
!
!   write(*,110)intrec%antalint,intrec%fraclink
!110 format('3XQ antalint: ',i3,' fraclinks: ',5i3)
! this will be stored in the proprec of this parameter
!
! SUCK ... this is nevereneding.  The ternary cation is the one which
! is neither bcat1 nor bcat1 i.e. not included in the mixed quad  
! assume bcat1 < bcat2
!   write(*,111)cat3,bcat1,bcat2,tcat
   if(cat3(1).eq.bcat1) then
      if(cat3(2).eq.bcat2) then
! cat1+cat2 is the binary
         tcat=cat3(3)
      else
! cat1+cat3 is the binary
         tcat=cat3(2)
      endif
   else
! cat2+cat3 is the binary
      tcat=cat3(1)
   endif
!
!   write(*,120)t1,tcat
! index of tersys array and the index of the ternary cation
! In MQMQA each ternary can have 3 sets of ternary parameter
! considered as modifications of the 3 adhaicent binary parameters
  tersyslink=t1
   cation=tcat
!
1000 continue
   return
 end subroutine mqmqa_add_tersys_link

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine ternary_factor1
!\begin{verbatim}
! subroutine ternary_factor1
 subroutine ternary_factor1(mqf,cxq,py3,dpy3dyi,tfa,tfb,tfd,tfz,&
      proprec,verbose)
! calculates the ternary factor of a parameter
   implicit none
   integer cxq
! py3 is the product of the fractions and
! dpy3dyi and d2py3 derivatives of this wrt to quads
   double precision py3,dpy3dyi(*)
! Claude 2026.10.15: for 2nd derivatives the factor is written py3=a*(1-b)**(r-1)
! with a=Y_a/D and b=Y_b/D where Y_a, Y_b and D are linear in the quads
! (D=1 if symmetric).  Returned are tfa=a, tfb=b, tfd=D and their derivatives
! tfz(q,1)=da/dq, tfz(q,2)=db/dq, tfz(q,3)=dD/dq.  2nd derivatives of py3
! are calculated from these in new_mqmqa_excess
   double precision tfa,tfb,tfd,tfz(mqmqa_data%nquad,3)
   logical verbose
! Only the composition factor is calculated here, the TPFUN value of the
! parameter and its T derivative are multiplied in new_mqmqa_excess
! cxq is the index of the compvar record with vk_ij, vk_ji and xi_ij, xi_ji
! py3 is the product of fractions for the parameter
! dpy3dyi is derivatives of fractions to be multiplied with the parameter
! tfa, tfb, tfd and tfz are used to calculate 2nd derivatives, see above
! proprec is the property record with the TPFUN expression and other data
   type(gtp_property), pointer :: proprec
   TYPE(gtp_mqmqa_var), pointer :: mqf
!\end{verbatim}
!
! This deals with the composition dependence of the ternary factor
!
! In 26.09.17 I come back to this code and I have learned a bit more,  Y_mk
! are in the TYPE gtp_mqmqa_var usually accessed by the pointer mqf%
! and they are called y_ik and their values are in mqf%y_ik(1..ncat)
! but they are not indexed by ylinks which is the constituent fractions
! The xi_ij variables are part of the compvar%xi_ij data structure
! related to the varkappa vk_ij and vk_ji (with asymmetries)
!
!---------------------------------------------------------------------------
!
! The Y_m/k values are in gtp_mqmqa_var, by pointer mqf
! The xi_ij are part of the compvar(cxq) type
! 
   integer cat1,cat2,cat3,t1,rpow,di
!
   double precision asymp,ff,gg,zz,ffm2
   integer tcat,catasym,nqx
   integer dd
   type(gtp_allinone), pointer :: box
   type(gtp_mqmqa_binary), pointer :: bfix
!
! xi_ij, xi_ji and y_ik must already be updated for the current quad
! fractions, this routine does not change them
!
! The ternary parameter L(ij,i,j,m;p,q,r) in new_mqmqa_excess contributes
!    x_ij*(vk_ij**ppow)*(vk_ji**qpow)*L*py3
! where i=cat1, j=cat2, m=cat3 and py3 is calculated here:
!
! symmetric (Kohler), or the Toop cation is m:
!
!   py3 = Y_m * ( 1 - xi_ij - xi_ji )**(r-1)
!
! the Toop cation is i (j and m in the same group):
!
!          Y_m             Y_j
!   py3 = -------- ( 1 -  ------- )**(r-1)
!          xi_ji           xi_ji
!
! the Toop cation is j (i and m in the same group):
!
!          Y_m             Y_i
!   py3 = -------- ( 1 -  ------- )**(r-1)
!          xi_ij           xi_ij
!
   rpow=proprec%asymdata%rpow
   if(rpow.le.0) then
      write(*,9)rpow
9     format('3XQ illegal power for ternary parameter ',i5)
      gx%bmperr=4399; goto 1000
   endif
!  tpfun not used in this subroutine
!  rtg=globaldata%rgas*ceq%tpval(1)
!  if(verbose) write(*,4)termm,rpow,rtg,rtg*tpfun(1)
!  write(*,3)cxq,mqf%compvar(cxq)%vk_ij,mqf%compvar(cxq)%vk_ji
!  write(*,2)mqf%xquad
!
! nqx set to number of quads
   nqx=mqmqa_data%nquad
   box=>mqf%compvar(cxq)
   bfix=>mqbinary(cxq)
   cat1=bfix%cat1
   cat2=bfix%cat2
!
! t1 is the link to the ternary in tersys, tcat is the index of the 3rd cation
   t1=proprec%asymdata%tersyslink
   tcat=proprec%asymdata%tcat
! identify the 3rd cation of the ternary
   if(tersys(t1)%el(1).eq.cat1) then
      if(tersys(t1)%el(2).eq.cat2) then
         cat3=tersys(t1)%el(3)
      else
         cat3=tersys(t1)%el(2)
      endif
   else
      cat3=tersys(t1)%el(1)
   endif
! zero result arrays
   gg=1.0d0
   do dd=1,nqx
      dpy3dyi(dd)=0.0d0
   enddo
   catasym=index(tersys(t1)%asymm,'T')
! the position of T (1, 2 or 3) in asymm is converted to a cation index
   if(catasym.gt.0) catasym=tersys(t1)%el(catasym)
! debug output
   if(mqter) write(*,7)t1,rpow,cat1,cat2,cat3,catasym,tcat
7  format('3XQ line 2796 in tf1: t1,rpow: ',2i2,', cat1/2: ',2i2,&
        ', cat3: ',i2,', Toop:',i2,', tcat:',i2)
! there are 3 ternary cases: symmetric or Toop cation is cat3,
!                            Toop cation is cat1,
!                            Toop cation is cat2
!
   if(catasym.eq.0 .or. catasym.eq.tcat) then
! symmetric or the Toop cation is the 3rd cation, box is compvar(cxq)
!   here only composition variables, multiply with L in calling routine
!
!   py3 = Y_m * ( 1 - xi_ij - xi_ji )**(r-1)    as y_ik*gg
!
      if(rpow.gt.1) then
         ff=(one-box%xi_ij-box%xi_ji)
         gg=ff**(rpow-1)
! Claude 2026.10.11: ffm2=ff**(rpow-2) replaces gg/ff which is 0/0=NaN
! when the 3rd cation is almost absent and ff rounds to zero
         ffm2=ff**(rpow-2)
! chain rule d(y_ik*gg)/dq = y_ik*dgg/dq + gg*dy_ik/dq with
!   dgg/dq = -(rpow-1)*ff**(rpow-2)*(dxi_ij/dq + dxi_ji/dq)
! the first term here, the second below (tcat is the same as cat3)
         do dd=1,nqx
            dpy3dyi(dd) = -(rpow-1)*ffm2*&
                 (bfix%dxi_ij(dd)+bfix%dxi_ji(dd)) * mqf%y_ik(tcat) 
         enddo
!      else
! this already set
!         gg=one
!         dpy3dyi=0.0d0
      endif
! if rpow=1 then above dpy3dy=0.0 and gg=1.0 were set above.  rpow<=0 illegal
      py3=mqf%y_ik(cat3)*gg
      do dd=1,nqx
         dpy3dyi(dd) = dpy3dyi(dd) + mqmqa_data%dy_ik(cat3,dd)*gg
      enddo
! Claude 2026.10.15: a=Y_m, b=xi_ij+xi_ji, D=1
      tfa=mqf%y_ik(cat3)
      tfb=box%xi_ij+box%xi_ji
      tfd=one
      do dd=1,nqx
         tfz(dd,1)=mqmqa_data%dy_ik(cat3,dd)
         tfz(dd,2)=bfix%dxi_ij(dd)+bfix%dxi_ji(dd)
         tfz(dd,3)=zero
      enddo
! debug output
      if(mqter) write(*,100)1,py3,gg,(dpy3dyi(dd),dd=1,nqx)
100   format('3XQ line 2827 mode, py3, gg:',i2,2(1pe12.4)/' dpy: ',(10(0pf5.2)))
   elseif(catasym.eq.cat1) then
!  cat1 is the Toop cation, cat2 and cat3 in the same group -------------
!
!          Y_m             Y_j
!   py3 = -------- ( 1 -  ------- )**(r-1)
!          xi_ji           xi_ji
!
! Claude 2026.10.10: py3 = asymp*gg with asymp=Y_m/xi_ji, so
!
! dpy3/dz = asymp*dgg/dz + gg*dasymp/dz.  zz must be set also when rpow=1
      zz=box%xi_ji**2
      asymp=mqf%y_ik(cat3)/box%xi_ji
      if(rpow.gt.1) then
         ff=(one-mqf%y_ik(cat2)/box%xi_ji)
         gg=ff**(rpow-1)
         ffm2=ff**(rpow-2)
! asymp*dgg/dz with gg=(1-Y_j/xi_ji)**(r-1)
         do dd=1,nqx
            dpy3dyi(dd) = -(rpow-1)*asymp*ffm2/zz*&
                 (mqmqa_data%dy_ik(cat2,dd)*box%xi_ji-mqf%y_ik(cat2)*bfix%dxi_ji(dd))
         enddo
! values for rpow=1 set above
      endif
      py3=asymp*gg
      do dd=1,nqx
         dpy3dyi(dd) = dpy3dyi(dd)+gg*&
              (mqmqa_data%dy_ik(cat3,dd)*box%xi_ji-&
              mqf%y_ik(cat3)*bfix%dxi_ji(dd))/zz
      enddo
! Claude 2026.10.15: a=Y_m/xi_ji, b=Y_j/xi_ji, D=xi_ji
      tfa=asymp
      tfb=mqf%y_ik(cat2)/box%xi_ji
      tfd=box%xi_ji
      do dd=1,nqx
         tfz(dd,3)=bfix%dxi_ji(dd)
         tfz(dd,1)=(mqmqa_data%dy_ik(cat3,dd)-tfa*tfz(dd,3))/tfd
         tfz(dd,2)=(mqmqa_data%dy_ik(cat2,dd)-tfb*tfz(dd,3))/tfd
      enddo
      if(mqter) write(*,100)2,py3,gg,(dpy3dyi(dd),dd=1,nqx)
! wow
   elseif(catasym.eq.cat2) then
! cat2 is the Toop cation, cat1 and cat3 in the same group -------------
!
!          Y_m             Y_i
!   py3 = -------- ( 1 -  ------- )**(r-1)
!          xi_ij           xi_ij
!
! Claude 2026.10.10: same correction as for cat1 above, asymp=Y_m/xi_ij
      zz=box%xi_ij**2
      asymp=mqf%y_ik(cat3)/box%xi_ij
      if(rpow.gt.1) then
         ff=(one-mqf%y_ik(cat1)/box%xi_ij)
         gg=ff**(rpow-1)
         ffm2=ff**(rpow-2)
! asymp*dgg/dz with gg=(1-Y_i/xi_ij)**(r-1)
         do dd=1,nqx
            dpy3dyi(dd) = -(rpow-1)*asymp*ffm2*&
                 (mqmqa_data%dy_ik(cat1,dd)*box%xi_ij-&
                 mqf%y_ik(cat1)*bfix%dxi_ij(dd))/zz
         enddo
      endif
      py3=asymp*gg
      do dd=1,nqx
         dpy3dyi(dd) = dpy3dyi(dd)+gg*&
              (mqmqa_data%dy_ik(cat3,dd)*box%xi_ij-&
              mqf%y_ik(cat3)*bfix%dxi_ij(dd))/zz
      enddo
! Claude 2026.10.15: a=Y_m/xi_ij, b=Y_i/xi_ij, D=xi_ij
      tfa=asymp
      tfb=mqf%y_ik(cat1)/box%xi_ij
      tfd=box%xi_ij
      do dd=1,nqx
         tfz(dd,3)=bfix%dxi_ij(dd)
         tfz(dd,1)=(mqmqa_data%dy_ik(cat3,dd)-tfa*tfz(dd,3))/tfd
         tfz(dd,2)=(mqmqa_data%dy_ik(cat1,dd)-tfb*tfz(dd,3))/tfd
      enddo
      if(mqter) write(*,100)3,py3,gg,(dpy3dyi(dd),dd=1,nqx)
! double wow
   endif
!
!----------------------------------------------------------------
1000 continue
   if(verbose) write(*,1010)py3,(dpy3dyi(di),di=1,6)
1010 format('3XQ leaving ternary factor G=',2(1pe12.4)/&
          '     dG/dx_ij=',6f10.6)
   return
 end subroutine ternary_factor1

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine convert_y2quadx
!\begin{verbatim}
 subroutine convert_y2quadx(sem,nint,jord,pquad)
! This is to fix the constitution variables for an MQMQX excess parameter.
! It has one AB/X quad index and 2 A/X and B/X quads and possibly a C/X one
! convert y fraction indexed in sem and jord to quad indices in parquad
!
! I am really really fedup with this model
!
   implicit none
   integer sem,nint,jord(2,*),pquad(*)
!\end{verbatim}
   integer ii,jj,nq3,kk,pair,qorder(4),lowa,highb,temp(4),nbx
!
! input data from database
!   write(*,*)'3XQ *** fixing MQMQA parameter composition variables',&
!        size(mqmqa_data%emquad),size(mqmqa_data%con2quad)
!   write(*,5)sem,jord(2,1:nint)
!   write(*,20)'emquad',(mqmqa_data%emquad(jj),jj=1,mqmqa_data%ncat)
!   write(*,20)'con2quad',(mqmqa_data%con2quad(jj),jj=1,mqmqa_data%nquad)
! pquad(1) should be the pair quad AB/X among sem, jord(2,1..nint)
   temp(1)=mqmqa_data%con2quad(sem)
! pquad(2) should be the alphabetically first  in quad AB/X, i.e A/X
! pquad(3) should be the alphabetically second in quad AB/X, i.e B/X
! pquad(4) should be the 4th quand, not including A or B 
   temp(2)=mqmqa_data%con2quad(jord(2,1))
! one may have jord(2,2)=0 here if vacancies
   if(jord(2,2).eq.0) then
      write(*,*)'3XQ Vacancy not allowed in MQMQA quad'
      gx%bmperr=4399; goto 1000
   endif
   temp(3)=mqmqa_data%con2quad(jord(2,2))
! the quad index related to temp(2) and temp(3) should be temp(1) ???
! check:
! emquad have the quad indices of all A/X quads, there are ncat of them.
! The index of a quad (i,j) where j>i is emquad(i)+j-i   
!   write(*,*)'3XQ values temp: ',temp(1),temp(2),temp(3)
   if(temp(2).gt.temp(3)) then
      write(*,*)'3XQ parameter has wrong order of A/X and B/X quads'
      stop 76
!   else
!      ii=mqmqa_data%emquad(temp(2))+temp(3)-temp(2)
!      write(*,*)'3XQ values of mixed quad index: ',temp(1),temp(2),temp(3),ii
!      if(temp(1).ne.ii) then
!         write(*,*)'3XQ problems with quad indices'
!         stop 77
!      endif
   endif
   nq3=3
   if(nint.eq.3) then
      nq3=4; temp(4)=mqmqa_data%con2quad(jord(2,3))
   endif
!   write(*,10)'first',(temp(ii),pquad(ii),ii=1,nq3)
! find the AB/X quad and the arrange the others
! all but one of the quads in temp(1..nq3) should be A/X quads
! and temp(2) should have the lowest index of the AB/x quad and temp(3)
! the highest.  Any temp(4) quad should not be A/X or B/X
! this code is horrible
!
   pair=0; lowa=0
   loop4: do ii=1,nq3
      pquad(ii)=temp(ii)
      qorder(ii)=ii
!
! qx is quad
! Calculate: quad(temp(1)*\xi(temp(3),temp(2)**ppow
!      write(*,*)'3XQ is this the pair?',pquad(ii),qorder(ii)
      loopax: do jj=1,mqmqa_data%ncat
!
! cycle loop4 if temp(ii) is an A/X quad
!
         if(temp(ii).eq.mqmqa_data%emquad(jj)) cycle loop4
      enddo loopax
! if we arrive here temp(ii) is a AB/X quad
      if(pair.eq.0) then
! do not exit as we want to check there is not a second pair
!         pair=ii; lowa=jj-1
! ERROR: we have to loop mequad again to find jj! Or program smarter
         pair=ii
!         write(*,*)'3XQ loop to find the A/X quad index'
         notneeded: do jj=1,mqmqa_data%ncat
            if(temp(ii).lt.mqmqa_data%emquad(jj)) exit notneeded
!            if(temp(ii).gt.mqmqa_data%emquad(jj)) then
!               lowa=jj-1
!               exit notneeded
!            endif
         enddo notneeded
         lowa=jj-1
! lowa saves the quad index of the A/X quad for the AB/X quad
!         write(*,*)'3XQ the pair is quad ',ii,lowa
      else
         write(*,*)'3XQ convert_y2quads found two pair fractions in a parameter'
         gx%bmperr=4399; goto 1000
      endif
   enddo loop4
! if lowa=0 we have not found the AB/X quad
   if(lowa.eq.0) then
      write(*,*)'3XQ cannot find the AB/X quad',(temp(ii),ii=1,nq3),&
      ', among ',(mqmqa_data%emquad(ii),ii=1,mqmqa_data%ncat)
      stop
   endif
! set the pair as first quad in pquad; maybe change qorder
!   write(*,30)pair,lowa,(qorder(ii),ii=1,nq3)
!   write(*,40)'3XQ pquad  before:',(pquad(ii),ii=1,nq3)
!   write(*,40)'3XQ qorder before',(qorder(ii),ii=1,nq3)
   if(pair.ne.1) then
! shift positions
      jj=pquad(1); kk=qorder(1)
      pquad(1)=pquad(pair); qorder(1)=qorder(pair)
      pquad(pair)=jj; qorder(pair)=kk
   endif
!   write(*,40)'3XQ pquad after:',(pquad(ii),ii=1,nq3)
!   write(*,40)'3XQ qorder after',(qorder(ii),ii=1,nq3)
! it seems OK here ..................
! now pquad(1) is the pair AB/X. make pquad(2) to be A/X and pquad(3) as B/X
! Probably there is a smart way but I am just fed up with this
! All other constituents must be single cations: A/X, B/X or C/X
!   write(*,*)'3XQ value of nq3',nq3
   if(nq3.eq.3) then
! It should be sufficient that temp(2) < temp(3)
! But if there is a 4th quad one has to eliminate the quad without A and B
      if(pquad(2).gt.pquad(3)) then
         if(pquad(3).ne.lowa) then
            write(*,*)'3XQ problems finding A/X quad',lowa,pquad(2)
            jj=pquad(2); pquad(2)=pquad(3); pquad(3)=jj
         endif
      endif
!      write(*,*)'3XQ order of pquad:',(pquad(kk),kk=1,nq3)
   else
! lowa must be the A/X quad because AB/X must be after A/X
! the difference between quad AB/X and A/X must be related to the B/X
! pquad(1) is the index of AB/X quad, the A/X quad is lowa
!      write(*,20)'emquad again',(mqmqa_data%emquad(jj),jj=1,mqmqa_data%ncat)
      highb=pquad(1)-mqmqa_data%emquad(lowa)
!      write(*,*)'3XQ value of highb',pquad(1),mqmqa_data%emquad(lowa),highb
! the B/X quad should be highb indices in emquad higher than lowa
      nbx=mqmqa_data%emquad(lowa+highb)
!      write(*,*)'3XQ tables are turning:',pquad(3),pquad(4),nbx
      if(pquad(3).ne.nbx) then
         if(pquad(4).ne.nbx) then
            write(*,*)'3XQ line 3261 circles are square'
            stop
         endif
         jj=pquad(4); pquad(4)=jj; pquad(3)=jj
      endif
!      write(*,*)'3XQ order of pquad:',(pquad(kk),kk=1,nq3)
   endif
! list everything
!   write(*,20)'emquad again',(mqmqa_data%emquad(jj),jj=1,mqmqa_data%ncat)
!   write(*,10)'final',(temp(ii),pquad(ii),ii=1,nq3)
!   write(*,666)(pquad(ii),ii=1,nq3)
!   write(*,*)'3XQ hit return to handle next parameter'
!   read(*,*)
!
1000 continue
   return
 end subroutine convert_y2quadx

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine set_quadfractions(phres,verbose,yfr)
!\begin{verbatim}
 subroutine set_quadfractions(phres,verbose)
! copy values from yfr to xquad, y_ik etc using con2quad
! mqmqa_data%initaties phase variables for new mqmqa excess model
! the normal fractions, used by the config entropy, already set
   implicit none
   type(gtp_phase_varres), pointer :: phres
   type(gtp_mqmqa_var), pointer :: mqmqaf
   logical verbose
!   type(gtp_equilibrium_data), pointer :: ceq
!\end{verbatim}
   integer ia,iq
!   write(*,10)
   mqmqaf=>phres%mqmqaf
   if(.not.associated(mqmqaf)) then
      write(*,*)'3XQ there is no mqmqaf record for this phase'
      stop
   end if
   if(verbose) write(*,20)size(mqmqa_data%con2quad),&
        (mqmqa_data%con2quad(ia),ia=1,mqmqa_data%nquad)
20 format('3XQ mqmqaf%con2quad: ',i3,2x,20i3)
   do ia=1,mqmqa_data%nquad
      iq=mqmqa_data%con2quad(ia)
! I am not sure how to copy from yfr to mqmqaf%xquad
!      write(*,*)'3XQ line 3262 U species: ',ia,iq,size(mqmqaf%xquad)
      mqmqaf%xquad(ia)=phres%yfr(iq)
      if(verbose) write(*,26)ia,phres%yfr(ia),iq,mqmqaf%xquad(iq)
26    format('3XQ the OC fraction: ',i3,1pe14.6,&
           ' is set to MQMQA quad: ',i3,1pe14.6)
   enddo
!  if(verbose) write(*,*)'3XQ calling calcasymvar for \varkappa_ij, \xi_ij etc.'
!   call calcasymvar(phres,0)
! I think second argument nonzero means NOT INITIATE
   call calcasymvar(phres,1)
!   if(verbose) write(*,*)'3XQ back from calcasymvar'
!
   return
 end subroutine set_quadfractions
 
!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine init_excess_asymm
!\begin{verbatim}
 subroutine init_excess_asymm(lokph)
! initaties phase variables for new mqmqa excess model
! called from gtp3B create_asymmetry
! number of independent quads, ic cations, ia anions (max 1)
   implicit none
! ic is number of cations, ia number of anions, there are also avalable globally
   integer lokph,jiy
!   type(gtp_phase_record), pointer :: phase
! there is a global mqmqa_data record to use!! <<<<<<<<<<<<<<<<<<,
!\end{verbatim}
   integer i,j,k,nseq,mm,nbinsys,ntercat,nn,binx,ix,jx
!   integer i,j,k,nseq,mm,apos,lcat,lnan,nbinsys,ntercat
! how to create xquad mm when we need a pointer to gtp_phase_varres?
   type(gtp_equilibrium_data), pointer :: ceq
   type(gtp_phase_varres), pointer :: phres
   type(gtp_mqmqa_var), pointer :: mqf
! Many properties are symmetric, for example xquad which has a single index
! and is indexed by ijkl(i,j,k,l) where ijkl(i,j,k,l)=ijkl(j,i,k,l)
! but other are unsymmetric such as varkappa and xi
!
   if(mqverbose) write(*,*)'3XQ In init_excess_asymm',lokph
!
   ceq=>firsteq
! I have forgotten how OC works.  When entering phases one can creat
! data structures in gtp_equilibrium_data (record pointer ceq)
! and these will be copied when new equilibrium records created
! (for example parallel calculations).  When a second gtp_equilibium_data
! has been created one iMUST NOT change this data_structure
! the line below creates a pointer to the gtp_mqmqa_var data inside ceq
! maybe problem with the array here ...
   i=1
! we loop back here from a few lines below
5  continue
      i=i+1
! this is very clumsy, but I have no better way
      phres=>ceq%phase_varres(i)
!      write(*,*)'loop: ',i,lokph,phres%phlink
      if(phres%phlink.ne.lokph) goto 5
!----------------------------------------------------------------
! we have found the mscl phase
!      write(*,*)'Found phase_varres for the mqmqa liquid phase',i
! set the pointer to the mqmqaf record
   mqf=>phres%mqmqaf
! xquad is declared globally in OC BUT maybe better if
! xquad is declared within the gtp3_phase_varres mqmqaf record ??????/
! The mqf below is part of gtp_phase_varres 
! initiate with equal amount
! The xquads in a sequental array and used ONLY to calculate excess parameters 
! number of binary cation combination, in a binary 11-12-22
! in xquad the order is sequential in the cation order
!    1   2   3   4  ..  n   ! n+1 n+2 .. 2n-1 ! 2n  2n+1 .. ! ... ! n(n+1)/2
!    1/1 1/2 1/3 1/4    1/n ! 2/2 2/3 .. 2/n  ! 3/3 3/4  .. ! ... ! n/n   
! the function ijklx(i,j,k,l) calculates the sequential index
! we have to initiate con2quad below with the corresponding cation indices
! now we can create the xquad array and other things in mqf 
   if(.not.allocated(mqf%xquad)) then
!      write(*,*)'3XQ allocating xquad',mqmqa_data%nquad,mqmqa_data%nconst
      allocate(mqf%xquad(mqmqa_data%nquad))
      mqf%xquad=1.0d0/mqmqa_data%nquad
   endif
!
!   write(*,*)'3XQ *** Creation of cross indices for fractions and quads below'
!
!   ncat=ic
!   nan=ia
!   write(*,10)trim(phlista(lokph)%name),mqmqa_data%ncat,mqmqa_data%nan
! initiate also values in mqmqa_data
!   write(*,*)'3XQ init_excess check:',mqmqa_data%ncon1,mqmqa_data%ncat,&
!        mqmqa_data%ncon2,mqmqa_data%nan,mqmqa_data%lcat
!   mqmqa_data%ncon1=ncat
!   mqmqa_data%ncon2=nan
!   mqmqa_data%lcat=ncat*(ncat+1)/2
! FNN/SNN ratio same for all pairs ...   in first work: qfnnsnn
!   allocate(mqmqa_data%etafs(ncat*nan))
!   mqmqa_data%etafs=2.4D0
! same as qfnnsnn
! the molefration xquad(1,2) is the same as xquad(2,1) and xquad
!   lcat=ncat*(ncat+1)/2
! lnan=1 if only one anion
!   write(*,*)'3xq value of lnan: ',mqmqa_data%lnan
!   lnan=nan*(nan+1)/2
! total number of quads, 
!>>>>>>> nquad, ncat, nan, lcat and lnan are global variables !!!!!!!!!!
! CHANGE TO USE VALUES IN MQMQA_DATA!!!
!   write(*,11)mqmqa_data%ncat,mqmqa_data%nan,mqmqa_data%nquad,&
!        mqmqa_data%ncon1,mqmqa_data%ncon2
!   if(mqmqa_data%ncat.gt.1 .and. mqmqa%data%nan.gt.1) then
! cations 1 and 2 form quads 1/1 1/2 2/2 but xquad(2,1) same as xquad(1,2)
! 11, 12, 22 are separate quad fractions
!      nquad=ncat*(ncat+1)/2*nan*(nan+1)/2
!   elseif(nan.eq.1) then
! frequently there will be a single anion
!      nquad=ncat*(ncat+1)/2
!   endif
!!
! varkappa and xi_ijis now part of allinone
66 continue
!
!   if(mqmqa_data%ncat.eq.2) goto 80
!   write(*,67)mqmqa_data%ncat*(mqmqa_data%ncat-1)*mqmqa_data%nan/2
! we have to intitiate several variables in each compvar
!   allocate(compvar(ncat*(ncat-1)*nan/2))
!
! HERE THE COMPVAR ARRAY IS CREATED line 3439, later called BOX
   allocate(mqf%compvar(mqmqa_data%ncat*(mqmqa_data%ncat-1)/2*mqmqa_data%nan))
! Claude 2026.10.16: the data independent of the constitution are in mqbinary
   if(allocated(mqbinary)) deallocate(mqbinary)
   allocate(mqbinary(size(mqf%compvar)))
!   write(*,*)'3XQ, initiating compvar for excess model variables',&
!        mqmqa_data%ncat,size(mqf%compvar)
   if(allocated(mqmqa_data%el2ancat)) then
!      write(*,69)
!      write(*,70)size(mqmqa_data%el2ancat),mqmqa_data%ncat,mqmqa_data%el2ancat
   else 
      write(*,4)
4     format('3XQ line 3663: The array mqmqa_data%el2ancat not allocated!'/&
           'Should have been done in correlate_const_and_quads')
      gx%bmperr=4399; goto 1000
   endif
!
   nseq=0
   mm=0
! it would have been better allocate compvar as this ...
   allocate(mqmqa_data%quad2compvar(mqmqa_data%ncat*(mqmqa_data%ncat+1)/2))
   dum1: do i=1,mqmqa_data%ncat
      dum2: do j=i,mqmqa_data%ncat
         nseq=nseq+1
         if(i.ne.j) then
            mm=mm+1
            mqmqa_data%quad2compvar(nseq)=mm
         else
            mqmqa_data%quad2compvar(nseq)=10000
         endif
      enddo dum2
   enddo dum1
!   write(*,71)mqmqa_data%quad2compvar
!
!-------------------------- moved initiation of y_ik before compvar
!   write(*,90)mqmqa_data%ncat*mqmqa_data%nan
   if(mqmqa_data%nan.ne.1) then
      write(*,91)
91    format(/'3XQ Sorry can only handle systems with 1 anion'/)
      stop mqmqa_data%nan
   endif
! y_ik varies with the current constitution
   allocate(mqf%y_ik(mqmqa_data%ncat*mqmqa_data%nan))
! for understanding the code later on, also save names of cations
!   write(*,*)'3XQ adding some information to the mqf data structure'
! data structures in gtp_mqmqa
!   write(*,'(a,10i3)')'3XQ line 3667 gtp_mqmqa%cat2species: ',&
!        mqmqa_data%cat2species
! emquad is constituent index of endmember species
!   write(*,'(a,10i3)')'3XQ line 3669 allocating names_y_ik'
   allocate(mqmqa_data%names_y_ik(mqmqa_data%ncat))
   allocate(mqmqa_data%spix_y_ik(mqmqa_data%ncat))
   allocate(mqmqa_data%spqx_y_ik(mqmqa_data%ncat))
! needed for asymmetries <<<<<<<<<<<<<<< this is where it is allocated
   allocate(mqmqa_data%el2quad(mqmqa_data%ncat))
!   write(*,*)'3XQ **** ALLOCATED EL2QUAD **** ',size(mqmqa_data%el2quad)
!   allocate(mqf%names_y_ik(mqmqa_data%ncat*mqmqa_data%nan))
! we want the name of constituent emquads for the y_ik
!   write(*,*)'3XQ line 3748 looking for y_ik species names',&
!        lokph,size(mqf%names_y_ik)
! list of constituent species are in phlista(lokph)%constitlist
!   write(*,*)'3XQ number of quad fractions: ',size(phlista(lokph)%constitlist)
!
! the name of y_ik should be the element names of emquads with a single cation
!      mqf%names_y_ik(jix)='cat_0'//char(ichar('0')+jix)
! this cannot be correct, we must fetch them from the phase record
   jiy=0
   nn=0
   do i=1,mqmqa_data%ncat
      do j=i,mqmqa_data%ncat
         nn=nn+1
         mm=phlista(lokph)%constitlist(nn)
         if(j.eq.i) then
! only save names when i=j         
            jiy=jiy+1
            mqmqa_data%names_y_ik(jiy)=splista(mm)%symbol
! remove numbers trailing -Q
            k=index(mqmqa_data%names_y_ik(jiy),'-Q')
            if(k.le.0) then
               write(*,*)'3XQ illegal quadname: ',mqmqa_data%names_y_ik(jiy)
            else
               mqmqa_data%names_y_ik(jiy)(k+2:)=' '
            endif
! Hm, mm is not correct, probably the order they were added
! maybe splista(mm)%alphaorder ?
!            write(*,82)nn,mm,splista(mm)%alphaindex,splista(mm)%symbol
            mqmqa_data%spix_y_ik(jiy)=splista(mm)%alphaindex
!            write(*,*)'3XQ y_ik index',mm,splista(mm)%alphaindex,nn
!            mqf%spix_y_ik(jiy)=splista(mm)
            mqmqa_data%spix_y_ik(jiy)=splista(mm)%alphaindex
!  mm is species index, nn is constituent index
            mqmqa_data%spqx_y_ik(jiy)=nn
! needed for asymmetry !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            mqmqa_data%el2quad(jiy)=nn
         endif
      enddo
   enddo
! check
!-------------------------------------------
! now initate record with asymmetries
!   write(*,*)'Allocating asymmetries',mqmqa_data%ncat
   if(allocated(tersys)) then
      write(*,*)'3XQ tersys already allocated'
      goto 66
   endif
   nseq=0
   binx=1
   if(mqmqa_data%nan.eq.1) then
      if(mqmqa_data%ncat.gt.1) then
         nbinsys=mqmqa_data%ncat*(mqmqa_data%ncat-1)/2
!...allocate ternary structure with asymmetry data
         if(mqmqa_data%ncat.gt.2) then
            ntercat=mqmqa_data%ncat*(mqmqa_data%ncat-1)*(mqmqa_data%ncat-2)/6
            allocate(tersys(ntercat))
! insert element indices
            mm=0
            do i=1,mqmqa_data%ncat-2
               do j=i+1,mqmqa_data%ncat-1
                  do k=j+1,mqmqa_data%ncat
! initiate all ternaries as symmetrical el(1) < el(2) < el(3)
                     mm=mm+1
                     if(mm.gt.ntercat) then
                        write(*,*)'wrong allocation of ntercat',mm,ntercat
                        stop
                     endif
                     tersys(mm)%seq=mm
                     tersys(mm)%el(1)=i
                     tersys(mm)%el(2)=j
                     tersys(mm)%el(3)=k
! tersys(mm)%emquads are the indices in mqf%spqx_y_ik(i) ....?
                     if(allocated(mqmqa_data%spqx_y_ik)) then
                        tersys(mm)%emquad(1)=mqmqa_data%spqx_y_ik(i)
                        tersys(mm)%emquad(2)=mqmqa_data%spqx_y_ik(j)
                        tersys(mm)%emquad(3)=mqmqa_data%spqx_y_ik(k)
                     else
                        write(*,*)'3XQ sorry mqmqa_data%spqx_y_ik)) not allocated'
                     endif
! set symmetric
                     tersys(mm)%asymm='KKK'
                     tersys(mm)%isasym=0
                     tersys(mm)%noasym=0
! index of the 3 binary systems associated with this ternary
                     tersys(mm)%binsys(1)=ibin(i,j,mqmqa_data%ncat)
                     tersys(mm)%binsys(2)=ibin(i,k,mqmqa_data%ncat)
                     tersys(mm)%binsys(3)=ibin(j,k,mqmqa_data%ncat)
!                     write(*,177)mm,tersys(mm)%el,tersys(mm)%binsys
                  enddo
               enddo
            enddo
!            write(*,17)mm
            if(mm.ne.ntercat) then
               stop 'ternary allocation error'
            endif
!         else
!            write(*,*)'3XQ No ternary data structures needed'
         endif
      else
         write(*,*)'A liquid with a single cation and anion not implemented'
         stop
      endif
   else
      write(*,*)'Systems with multiple anions not implemented'
      stop
   endif
! ------------- copy the species indices to compvar(
!   do nn=1,size(mqf%names_y_ik)
!   write(*,95)size(mqf%names_y_ik),&
!        (trim(mqf%names_y_ik(nn)),nn=1,size(mqf%names_y_ik))
!   enddo
!
! with multiple anion derivatives add dimension nan also
! its content is set in varkappa1
!
!   write(*,*)'3XQ line 3743 calling pairfracs'
!   call pairfracs(.true.,phres)
! the .true. forces some listing inside pairfracs
   call pairfracs(.false.,phres)
!
!-------------------------- moved initiation of y_ik above
   nseq=0
!   write(*,*)'3XQ initiating compvar in line 3524:',size(mqf%compvar)
   first: do i=1,mqmqa_data%ncat-1
      second: do j=i+1,mqmqa_data%ncat
! initiallize allinone record, allocated as compvar array, called box later
         nseq=nseq+1
! these indices are from 1 to n-1 ignoring anions and actual element/species
         mqbinary(nseq)%cat1=i
         mqbinary(nseq)%cat2=j
! these are the element indices in OC
! These should be cation species as set above!!
!         if(i.gt.mqmqa_data%xanionalpha) mqf%compvar(nseq)%elcat1=i+1
!         if(j.gt.mqmqa_data%xanionalpha) mqf%compvar(nseq)%elcat2=j+1
! these are species indices of cations
!         mqf%compvar(nseq)%elcat1=mqf%spix_y_ik(i)
!         mqf%compvar(nseq)%elcat2=mqf%spix_y_ik(j)
! Claude 2026.10.16: removed elcat1/2, elan, quadicat1/2, qcat1/2, qan,
! seq and boxlastupdate, they were only listed
         mqbinary(nseq)%anion=1
! ivk_ij, jvi_ji, kvk_ijk, xi_ij etc allocated in init_varkappa_symmetry
!         or when asymmetric in loop_tersys
! NOTE vk_ij, xi_ij are single variables in each box, no need to allocate
         mqf%compvar(nseq)%vk_ij=0.0d0
         mqf%compvar(nseq)%vk_ji=0.0d0
         mqf%compvar(nseq)%xi_ij=0.0d0
         mqf%compvar(nseq)%xi_ji=0.0d0
! For identifying m used in eq.25 or 26 in Max paper for ternary excess
! in varkappa1 allocate arrays for which quad fractions vk and xi depend
! they can be different for each compvar
! %dvk_ij and %vdk_ji are single variables, arrays for derivatives
! %dvkx_ij and %vdkx_ji are type(zquad) ??, alternative arrays for derivatives
! allocated at first calculation
         allocate(mqbinary(nseq)%dxi_ij(mqmqa_data%nquad)) ! dxi_ij/dquad_k
         allocate(mqbinary(nseq)%dxi_ji(mqmqa_data%nquad)) ! dxi_ji/dquad_k
! The arrays dxi_ij are allocated here and assigned below
         mqbinary(nseq)%dxi_ij=0.0d0
         mqbinary(nseq)%dxi_ji=0.0d0
!         write(*,77)nseq,i,j
      enddo second
   enddo first

! Set xi_ij coefficients for a symmetric system xi_ij = y_i/k; xi_ji = y_j/k
!
!   write(*,*)'3XQ line 3939 initiate symmetric w_ij and w_ji'
   do ix=1,size(mqf%compvar)
      do jx=1,mqmqa_data%nquad
         mqbinary(ix)%dxi_ij(jx)=mqmqa_data%dy_ik(mqbinary(ix)%cat1,jx)
         mqbinary(ix)%dxi_ji(jx)=mqmqa_data%dy_ik(mqbinary(ix)%cat2,jx)
      enddo
   enddo
!
! initiate newXupdate, there is a newupdate I do not know where it is declared
   newXupdate=0
!
!888 continue
! Add code to handle asymmetries for the MQMQA phase if there is any
! characters in the mqmqa_data%tdbasymmetries
! this is called in set_ternary_asymmetry_tdb
!   if(allocated(mqmqa_data%tdbasymmetries)) then
!      write(*,*)'3XQ line 3674 there are asymmetries!',&
!           len_trim(mqmqa_data%tdbasymmetries)
!      call set_tdbasymmetries(phres)
!   endif
!
1000 continue
!
! REMOVE ncat from global data structure
!  write(*,99)mqmqa_data%ncat,mqmqa_data%nquad,size(phres%yfr),size(mqf%compvar)
!
   return
 end subroutine init_excess_asymm

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine pairfracs
!\begin{verbatim}
 subroutine pairfracs(list,phres)
! calculate all pair fractions from a set of quad fractions
! if there is a single anion
   implicit none
   logical list
   type(gtp_phase_varres), pointer :: phres
!\end{verbatim}
   integer i,j,v,dd,seq
   type(gtp_mqmqa_var), pointer :: mqf
! mqf is a pointer!!
!
   seq=0
   mqf=>phres%mqmqaf
!
   if(.not.allocated(mqf%xquad)) then
      write(*,*)'xquad not allocated'
      stop
   endif
   if(list) write(*,5)mqmqa_data%ncat,1,mqmqa_data%nquad
5  format('3XQ In pairfracts ncat=',i2,' and nan=',i2,' and nquad=',i3)
!
! For Kohler model:
! y_ik(i)  is 0.5*w_ii + 0.5\sum_j 0.5* w_ij
! When asymmetric the y_i/k can have mode terms, adding a second y_\nu/k
! Following Max paper eq.11 (if 2 or more anions eq.20 should be used)
!
! Calculate y_ik based on dy_ik which are arrays of constants  ncat*(ncat-1)/2
!         quad pairs:   11  12  13  14  22  23  24  33  34  44
!       quad indices:   1   2   3   4   5   6   7   8   9   10  ijklx(i,j,1,1)
! dy_ik(1:1..nquad) is  1.0 0.5 0.5 0.5 -   -   -   -   -   -
! dy_ik(2:1..nquad) is  -   0.5 -   -   1.0 0.5 0.5 0   -   -
! dy_ik(3:1..nquad) is  -   -   0.5 0   -   0.5 -   1   0.5 -
! dy_ik(4:1..nquad) is  -   -   -   0.5 -   -   0.5 -   0.5 1
!
! With asymmetries y_ik = \sum y_ik + y_i\nu  
!
   if(mqmqa_data%nan.ne.1) then
      write(*,*)'Cannot calculate pair fractions more than a single anions'
      stop
   endif
! write(*,*)'3XQ allocating mqmqa_data%%dy_ik: ',ncat,nan,nquad, assume nan=1
! dy_ik is a structure information, independent of current constitution
! This failes when mqmqa_data%nan > 1, check above that nan=1
!   if(.not.allocated(mqmqa_data%dy_ik)) then
   if(.not.allocated(mqmqa_data%dy_ik)) then
!    write(*,*)'3XQ line 3859 already allocated dy_ik',size(mqmqa_data%dy_ik),&
!           mqmqa_data%ncat*mqmqa_data%nquad
!   else
!      write(*,*)'3XQ line 3872 allocating dy_ik'
!      allocate(mqmqa_data%dy_ik(mqmqa_data%ncat,mqmqa_data%nquad))
      allocate(mqmqa_data%dy_ik(mqmqa_data%ncat,mqmqa_data%nquad))
   endif
   mqmqa_data%dy_ik=0.0d0
!
!   write(*,*)'3XQ line 4015 in pairfracs initiating dy_ik'
   catloop1: do i=1,mqmqa_data%ncat
! loop will count each quad once including 11, 22 etc. Loops work for i=1
      v=0
      catloop2: do j=i,mqmqa_data%ncat
! the function ijklx(i,j,1,1) returns index of quad 
         v=v+1
         seq=ijklx(i,j,1,1)
         if(i.eq.j) then
            mqmqa_data%dy_ik(i,seq)=1.0D0
         elseif(j.gt.i) then
! this works !!!
            mqmqa_data%dy_ik(i,seq)=0.5D0
            mqmqa_data%dy_ik(j,seq)=0.5D0
         endif
      enddo catloop2
   enddo catloop1
!
! a lot of trouble finding this
   if(list) then
      write(*,6)
6     format(/'3XQ line 3843 Listing pair fractions'/&
           'dy_ik  quad: 1   2   3   4   5   6')
      do i=1,mqmqa_data%ncat
         write(*,12)i,(mqmqa_data%dy_ik(i,dd),dd=1,mqmqa_data%nquad)
12       format('dy_ik(',i1,',*): ',20F4.1)
      enddo
   endif
! now fix the xi_ij expressions as functions of w_ij assuming Kohler
!   write(*,*)'3XQ line 3858 initiating xi_ij variables.',&
!        size(mqf%compvar),size(mqf%y_ik)
!
! TYPE gtp_mqmqa_var has declations for y_ik
! gtp_allinone has declarations for vk_ij and xi_ij 
! mqf    is pointer to gtp_phase_var
! parres is pointer to gtp_phase_varres
!   phres=>mqf%phresq

   if(list) write(*,*)'3XQ exiting pairfracs'
   return
!
 end subroutine pairfracs

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable function ibin(i,j,n)
!\begin{verbatim}
 integer function ibin(i,j,n)
! i and j are cations, there are n cations
! to find the indices of binaries a-b, a-c and c-b for ternary a-b-c
! when there are n elements, a<b<c
! iab=ibin(a,b,n)
! iac=iab+(c-b)
! ibc=ibin(b,c,n)
! provided by AI Claude ....
   implicit none
   integer i,j,n
!\end{verbatim}
   integer lo,hi
   lo=min(i,j); hi=max(i,j)
   ibin=(lo-1)*(2*n-lo)/2+(hi-lo)
 end function ibin
   
!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable function ijklx(i,j,k,l)
!\begin{verbatim}
 integer function ijklx(i,j,k,l)
! i and j are cations, the order irrelevant
! k and l are anions, the order irrelevant
! always use the lowest value of i and j as first index below
! always use the lowest value of k and lj as first index below
   implicit none
   integer i,j,k,l
!\end{verbatim}
   integer iquad,kquad,a
!
   iquad=0
! Important order!!!
! Note i,j same as j,i and k,l same as l,k, lowest index always first
! Index order: 
!          1          2              ncat     ncat+1    ncat+2
!   (1,1,1,1), (1,2,1,1), ... (1,ncat,1,1), (2,2,1,1) (2,3,1,1) ... 
!   (2,ncat,1,1), (3,3,1,1), ... (3,ncat,1,1), (4,4,1,1) ... (ncat,ncat,1,1)
!   (1,1,1,2), (1,2,1,2), ... (1,ncat,1,2), ... (ncat,ncat,1,2), 
!   (1,1,2,2), (1,2,2,2), ... (ncat,ncat,2,2), (1,1,3,3), (1,2,3,3),  ... 
!   (ncat,ncat,nan,nan)
! indices (2,1,1,1) is same as (1,2,1,1) !
!------------------------------
! confusion where ncat,nan etc are stored
!   write(*,*)'Calling ijklx with: ',i,j,k,l
!   write(*,5)mqmqa_data%ncon1,mqmqa_data%ncon2,mqmqa_data%nconst,&
!        mqmqa_data%npair,mqmqa_data%lcat
!5  format('ijklx fixed values',2i4,2x,5i4)
! The cation index i,j order i<=j to find (i-1)*ncat-i*(i-1)/2+j
! The anion index  k,l order k<=l to find (k-1)*nan-k*(k-1)/2+l
! For each set of anion indices there are lcat=ncat*(ncat+1)/2 cation fractions
   if(i.le.0 .or. i.gt.mqmqa_data%ncon1 .or. &
        j.le.0 .or. j.gt.mqmqa_data%ncon1) then
      write(*,7)'cation',i,j,mqmqa_data%ncon1
7     format('3XQ in ijklx wrong ',a,' indices: ',3i4)
      goto 2000
   endif
   if(k.le.0 .or. k.gt.mqmqa_data%ncon2 .or. &
        l.le.0 .or. l.gt.mqmqa_data%ncon2) then
      write(*,7)'anion',l,k,mqmqa_data%ncon1
      goto 2000
   endif
!
   if(l.lt.k) then
      kquad=(l-1)*mqmqa_data%ncon2-l*(l-1)/2+k-1
!      write(*,10)l,k,mqmqa_data%ncon2,kquad
   else
      kquad=(k-1)*mqmqa_data%ncon2-k*(k-1)/2+l-1
!      write(*,10)k,l,mqmqa_data%ncon2,kquad
   endif
!        
   if(j.lt.i) then
      iquad=(j-1)*mqmqa_data%ncon1-j*(j-1)/2+i
!      write(*,20)j,i,mqmqa_data%ncon1,kquad
   else
      iquad=(i-1)*mqmqa_data%ncon1-i*(i-1)/2+j
!      write(*,20)i,j,mqmqa_data%ncon1,kquad
   endif
   iquad=kquad*mqmqa_data%lcat+iquad
!   write(*,30)iquad,kquad,lcat,i,j,k,l
   if(iquad.gt.mqmqa_data%nconst) goto 1000
   ijklx=iquad
!   write(*,*)'Return from ijklx with:',iquad
!
77 continue
   return
! errors 
1000 write(*,1010)i,j,k,l,mqmqa_data%ncon1,mqmqa_data%ncon2,mqmqa_data%lcat,&
          kquad,iquad
1010 format(' *** Indexing error in ijklx',4i4,2x,7i5,/'Stop!!!!')
   gx%bmperr=4399
   goto 77
!  
2000 continue
   write(*,2010)i,j,k,l,mqmqa_data%ncon1,mqmqa_data%ncon2
2010 format('3XQ In ijklx quad indices outside limits',4i3,5x,2i3)
   gx%bmperr=4399
   goto 77
 end function ijklx

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!
!\addtotable subroutine mqmqa_quad_cat_an(iq,c1,c2,a1,a2)
!\begin{verbatim}
 subroutine mqmqa_quad_cat_an(iq,c1,c2,a1,a2)
! Claude 2026.11.06: return the cation indices c1<=c2 and anion indices
! a1<=a2 (sublattice indices) of quad iq, c1=c2 or a1=a2 if the same
! constituent twice.  Uses pair2cat and pair2an, only for 2 or more anions.
   implicit none
   integer iq,c1,c2,a1,a2
!\end{verbatim}
   integer jj,pp
   c1=0; c2=0; a1=0; a2=0
   pp=mqmqa_data%contyp(5,iq)
   if(pp.gt.0) then
! a pair A/X
      c1=mqmqa_data%pair2cat(pp); c2=c1
      a1=mqmqa_data%pair2an(pp); a2=a1
      goto 1000
   endif
! the 2 or 4 pairs of an SNN quad are in contyp(6..9)
   do jj=6,9
      pp=mqmqa_data%contyp(jj,iq)
      if(pp.le.0) exit
      if(c1.eq.0) then
         c1=mqmqa_data%pair2cat(pp)
      elseif(mqmqa_data%pair2cat(pp).ne.c1) then
         c2=mqmqa_data%pair2cat(pp)
      endif
      if(a1.eq.0) then
         a1=mqmqa_data%pair2an(pp)
      elseif(mqmqa_data%pair2an(pp).ne.a1) then
         a2=mqmqa_data%pair2an(pp)
      endif
   enddo
   if(c2.eq.0) c2=c1
   if(a2.eq.0) a2=a1
   if(c2.lt.c1) then
      jj=c1; c1=c2; c2=jj
   endif
   if(a2.lt.a1) then
      jj=a1; a1=a2; a2=jj
   endif
1000 continue
   return
 end subroutine mqmqa_quad_cat_an

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!


!\addtotable subroutine new_ternary_asym(asymter,new_toop,phres)
!\begin{verbatim}
 subroutine new_ternary_asym(asymter,new_toop,phres,xverbose)
   implicit none
   integer asymter,new_toop
   type(gtp_phase_varres), pointer :: phres
   logical xverbose
!\end{verbatim}
! This symbroutine modifies the vk_ij and xi_ij for a ternary with a new Toop.
! asymter is the index of the ternary a-b-c in tersys and new_toop
! is the cation which is Toop constituent.  The 2 binaries with the Toop
! cation must have their vk_ij modified.  
! IMPORTANT: existing Toop elements for these binaries are taken into account
! We have to find the 2 compvar for these binaries with existing aymmetries
! THERE IS NO WAY TO HANDLE REMOVING AN ASYMMETRY  ---- YES THERE IS
   integer t1
   type(gtp_mqmqa_var), pointer :: mqf
! tersys is a global variable
!   type(gtp_terdata), pointer :: tersys
!
! Declartion of variables from varkappa1
!   integer mii,mij,mjj,ia
! this is the compvar record ... box should not be used
   type(gtp_mqmqa_binary), pointer :: bfix
   logical verbose
!
   character*3 asymmetric
   integer ia,jx
!
   integer cat1,cat2
! mixed update
! If a binary i-j is part of 2 or more asymmetric ternaries i-j-\nu, i-j-\gamma
! the quad fraction w_\nu\gamma should be added to kvk_ijk (the denomonator)
! of kvk_ijk
! debug output
   integer nn
!
!
! debug
   verbose=xverbose
   if(verbose) write(*,*)'3XQ in new_ternary_asymmetry',asymter,new_toop
   asymmetric='KKK'
   t1=asymter
   if(new_toop.lt.1 .or. new_toop.gt.3) then
!      write(*,*)'3XQ new_ternary_asymmetry illegal Toop',new_toop
!      goto 1000
! Attempt to allow remove asymmetry
      asymmetric='KKK'
      tersys(t1)%isasym(1)=0
      tersys(t1)%isasym(2)=0
      tersys(t1)%isasym(3)=0
   else
      asymmetric(new_toop:new_toop)='T'
      tersys(t1)%isasym(new_toop)=1
   endif
   mqf=>phres%mqmqaf
   ia=1
   tersys(t1)%asymm=asymmetric
!
   if(verbose) write(*,17)t1,tersys(t1)%asymm,tersys(t1)%isasym
17 format('3XQ line 4264 in_new_ternary_asym ',i3,'  "',a,'" ',3i3)
!
!   write(*,*)'3XQ line 4404 added asymmetries for xi_ij in loop'
   do nn=1,size(mqf%compvar)
      bfix=>mqbinary(nn)
      cat1=bfix%cat1; cat2=bfix%cat2
      if(verbose) write(*,18)nn,cat1,cat2
18    format('3XQ set asymmetries for varkappa ',i2,' with cations: ',2i3)
! inititiate as symmetric, use the [ ... ] facility to store integers
! ijklx generate the index of the quadruple to the cation
!   this_ij=[ijklx(cat1,cat1,ia,ia)]
!   this_ji=[ijklx(cat2,cat2,ia,ia)]
!   denom_ij=[ijklx(cat1,cat2,ia,ia)]
! remove any previous values in box%
      if(allocated(bfix%ivk_ij)) deallocate(bfix%ivk_ij)
      if(allocated(bfix%jvk_ji)) deallocate(bfix%jvk_ji)
      if(allocated(bfix%kvk_ijk)) deallocate(bfix%kvk_ijk)
! Here this_ij and this_ji are inititaed for a symmetric ternary
      bfix%ivk_ij=[ijklx(cat1,cat1,ia,ia)]
      bfix%jvk_ji=[ijklx(cat2,cat2,ia,ia)]
! All quadruplets for ivk_ij and jvk_ji are added automatically to divisor
! but we may have to add explicitly mixed quadruplets below
!   box%kvk_ijk=[ijklx(cat1,cat2,ia,ia)]
! reinitiate also xi_ij and xi_ji
!      write(*,*)'3XQ line 4441 reinitiate xi_ij and xi_ji'
!      box%dxi_ij=0.0d0
!      box%dxi_ji=0.0d0
!
!      write(*,90)cat1,(mqmqa_data%dy_ik(cat1,jx),jx=1,mqmqa_data%nquad)
!      write(*,90)cat2,(mqmqa_data%dy_ik(cat2,jx),jx=1,mqmqa_data%nquad)
!90    format('3XQ line 4449 dy_ik:',i2,15f5.1)
!
      do jx=1,mqmqa_data%nquad
!  dy_ik(cat1,jx) is 1.0 for the emquad and  0.5 for quads with cat1 or cat2
         bfix%dxi_ij(jx)=mqmqa_data%dy_ik(cat1,jx)
         bfix%dxi_ji(jx)=mqmqa_data%dy_ik(cat2,jx)
      enddo
!      write(*,100)'xi_ij',box%dxi_ij
!      write(*,100)'xi_ji',box%dxi_ji
!100   format('3XQ line 4552 reinitiated ',a,': '/15f5.1)
!      enddo
! inside this loop set asymmetries for all ternaries
      call loop_all_ternaries(phres,bfix,nn,verbose)
   enddo
!
!-------------------------------------------------------------------
   if(verbose) then
      call list_compvar(phres)
      write(*,*)'3XQ exit new_ternary_asym'
   endif
!
   return
 end subroutine new_ternary_asym

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!
!
!\addtotable subroutine loop_all_ternaries
!\begin{verbatim}
 subroutine loop_all_ternaries(phres,bfix,nbin,inverbose)
!
! This is at least the 5th time I rewrite this routine
! Claude 2026.10.16: called with bfix, the record mqbinary(nbin) for the binary
! It is called for a binary in "box" and tests if this binary i-j 
! has any asymmetries by looping all ternaries in tersys to check
! Any ternary with an asymmetry can modify the expressions for 
! the box%ivk_ij and box%jvk_ji and their denominator %kvk_ijk
! The %ivk_ij, %jvk_ji and %kvk_ijk arrays are sums of w_ij fraction variables
!
! Inside this routine three local allocatable arrayes keeps track of the
! asymmetries and at the end they are copied to the global box$ivk_ij etc
!
   implicit none
   type(gtp_phase_varres), pointer :: phres
   integer nbin
   type(gtp_mqmqa_binary), pointer :: bfix
   logical inverbose
!\end{verbatim}
!
   integer, allocatable, dimension(:) :: this_ij, this_ji
   type(gtp_mqmqa_var), pointer :: mqf
   integer ia,cat1,cat2,t1,toopel,toop,elk,elm,nn,mix,mjx,myx,mm
   logical verbose
   integer di
!   
   mqf=>phres%mqmqaf
   verbose=inverbose
!
   if(verbose) write(*,10)nbin,bfix%cat1,bfix%cat2
10 format(/'3XQ loop ternary asymmetries for varkappa and xi ',i3,5x,2i3)
   ia=1
   cat1=bfix%cat1; cat2=bfix%cat2
!
!   write(*,3)'Symmetric','w_ij',cat1,cat2,box%dxi_ij
!   write(*,3)'Symmetric','w_ji',cat1,cat2,box%dxi_ji
!3  format('3XQ line 4479 ',a,' list of ',a,': ',2i3/15f5.1)
!
! inititiate as symmetric, use the [ ... ] facility to store integers
! ijklx generate the index of the quadruple to the cation
!   this_ij=[ijklx(cat1,cat1,ia,ia)]
!   this_ji=[ijklx(cat2,cat2,ia,ia)]
!   denom_ij=[ijklx(cat1,cat2,ia,ia)]
   this_ij=[cat1]
   this_ji=[cat2]
! MOVED TO CALLING ROUTINE remove any previous values in box%
!   if(allocated(box%ivk_ij)) deallocate(box%ivk_ij)
!   if(allocated(box%jvk_ji)) deallocate(box%jvk_ji)
!   if(allocated(box%kvk_ijk)) deallocate(box%kvk_ijk)
! Here this_ij and this_ji are inititaed for a symmetric ternary
!   box%ivk_ij=[ijklx(cat1,cat1,ia,ia)]
!   box%jvk_ji=[ijklx(cat2,cat2,ia,ia)]
! All quadruplets for ivk_ij and jvk_ji are added automatically to divisor
! but we may have to add explicitly mixed quadruplets below
!   box%kvk_ijk=[ijklx(cat1,cat2,ia,ia)]
!
!
!   write(*,3)
!3  format('3XQ looping all ternaries')
   terloop:do t1=1,size(tersys)
! first check if this varkappa is part of this ternary!!
      
      toop=index(tersys(t1)%asymm,'T')
!      if(tersys(t1)%asymm.eq.'KKK') then
      if(toop.le.0 .or. toop.gt.3) then
         cycle terloop
      endif
      toopel=tersys(t1)%el(toop)
      if(verbose) write(*,7)t1,cat1,cat2,toop,toopel
7     format('3XQ ternary ',i2,' is asymmetric ',2i3,5x,2i3)
! check if this box is part of this ternary
! note cat1<cat2 always and tersys(t1)%el(1..3) ordered increasingly
      do nn=1,3
         if(cat1.eq.tersys(t1)%el(nn)) then
            do mm=nn+1,3
               if(cat2.eq.tersys(t1)%el(mm)) then
                  goto 12
               endif
            enddo
         endif
      enddo
! this can be detected earlier ....
      if(verbose) write(*,11)cat1,cat2,tersys(t1)%el
11    format('3XQ the binary ',2i2,' is not part of the ternary ',3i2)
      cycle terloop
!
! this box is part of this ternary !!
12    continue
! toop is 1, 2 or 3.  toopel is actual index of Toop cation
! we have a Toop ternary %el(1..3) and a binary cat1-cat2
! if neither cat1 nor cat2 is a Toop element this box is unchanged
      if(toopel.ne.cat1 .and. toopel.ne.cat2) then
         cycle terloop
      endif
! This seems clumsy but we need to know the third cation
!  tersys(t1)%el is ordered increasingly and cat2 > cat1
      find3rd: do nn=1,3
         if(tersys(t1)%el(nn).eq.cat1 .or. &
              tersys(t1)%el(nn).eq.cat2) cycle find3rd
         goto 50
      enddo find3rd
      cycle terloop
!
! found the third cation
50    continue
      elk=tersys(t1)%el(nn)
! If toopel is neither box%cat1 nor box%cat2 loop
!---------------------------------------------
! Nathalie algorithm, similar to the one I already tried but messed up
! Loop on the binaries ij
!    vk_ij = x_ii
!    vk_ji = x_jj
!    denominator = x_ii + x_jj
!    Loop on the ijk
!        if i Toop
!            vk_ji += x_kk 
!            denominator += x_kk
!        if j Toop    
!            vk_ij += x_kk
!            denominator += x_kk
!            Add the mixed terms
!----------------------------------
!
! WE MUST ALSO SET ASYMMETRIES FOR xi_ij and y_ik !!! <<<<<<<<<<<
!
!-----------------------------------
      if(toopel.eq.cat1) then
! cat1 is the Toop, then add elk to this_ji
! addquad is .TRUE. if the cation elk is not alreay in this_ij
!         if(addquad(box%jvk_ji,elk,elk) then
         if(addcat(this_ji,elk)) then
! addcat return .TRUE. if elk is not already in this_ji
            this_ji = [this_ji, elk]
         endif
      elseif(toopel.eq.cat2) then
         if(addcat(this_ij, elk)) then
! addcat return .TRUE. if elk is not already in this_ij
            this_ij = [this_ij, elk]
         endif
      endif
   enddo terloop
!----------------------------------------------------------
!
! When we are here we have looped all ternaries for one varkappa box
! and collected all asymmetries involving this box.
! Generate the arrays ivk_ij, jvk_ji and kvk_ijk with quadruplet indices
! if no asymmetries size(this_ij) and size(this_ji) is unity 
!
! We should also add asymmetries to box%xi_ij and box%xi_ji ********
!
   if(verbose) then
      write(*,300)'this_ij: ',size(this_ij),this_ij
      write(*,300)'this_ji: ',size(this_ji),this_ji
300   format('3XQ After terloop: ',a,' with ',i2,' cations: ',10i3)
   endif
   mixed1a: do mix=2,size(this_ij)
! Add any asymmetric cations quadruplets and their mixed ones
      elk=this_ij(mix)
      bfix%ivk_ij=[bfix%ivk_ij, ijklx(elk,elk,ia,ia), ijklx(cat1,elk,ia,ia)]
!
! Added for ternary parameters which use xi_ij
! Add the y_ik of elk cation
!      write(*,404)'Symmetric: ',cat1,cat2,elk,box%dxi_ij
      do di=1,mqmqa_data%nquad
         bfix%dxi_ij(di)=bfix%dxi_ij(di)+mqmqa_data%dy_ik(elk,di)
      enddo
! this is the asymmetric list
!      write(*,405)box%dxi_ij
!
      mixed1b: do myx=mix+1,size(this_ij)
! if there are 2 or more ternaries with toop ... add their mixed quadruplets
         elm=this_ij(myx)
! Claude 2026.09.28: elm is taken from this_ij so addcat(this_ij,elm) was
! always false and x_elk,elm never added.  Check the quad list instead.
         if(addquad(bfix%ivk_ij, elk, elm)) then
            bfix%ivk_ij=[bfix%ivk_ij, ijklx(elk,elm,ia,ia)]
         endif
      enddo mixed1b
   enddo mixed1a
!
   mixed2a: do mjx=2,size(this_ji)
      elk=this_ji(mjx)
      bfix%jvk_ji=[bfix%jvk_ji, ijklx(elk,elk,ia,ia), ijklx(cat2,elk,ia,ia)]
!
! Added for ternary parameters which use xi_ji
! Add the y_ik of elk cation
!      write(*,406)'Symmetric: ',cat1,cat2,elk,box%dxi_ji
      do di=1,mqmqa_data%nquad
         bfix%dxi_ji(di)=bfix%dxi_ji(di)+mqmqa_data%dy_ik(elk,di)
      enddo
!      write(*,405)box%dxi_ji
!405   format(10f5.2)
!      
      mixed2b: do myx=mjx+1,size(this_ji)
! if there are 2 or more ternaries with toop ... add their mixed quadruplets
         elm=this_ji(myx)
         if(addquad(bfix%jvk_ji, elk, elm)) then
            bfix%jvk_ji=[bfix%jvk_ji, ijklx(elk,elm,ia,ia)]
         endif
      enddo mixed2b
   enddo mixed2a
!
! The denominator kvk_ijk is the sum of ivk_ij and jvk_ji + some mixed terns
   if(verbose) write(*,180)size(this_ij),size(this_ji)
180 format('3XQ now the denominator',2i3)
   bfix%kvk_ijk=[ijklx(cat1,cat2,ia,ia)]
!
   mixed1c: do mix=1,size(this_ij)
      elk=this_ij(mix)
! problem with testcase for vk_34/vk_43 with w_11 in ij and just w_44 in ji
      mixed2c: do mjx=1,size(this_ji)
! loop from 1 as first item in this_ij w_ij is default
! BUT this may generate many duplicate ij
         elm=this_ji(mjx)
         if(elk.eq.elm) cycle mixed2c
         if(verbose) write(*,190)mix,mjx,elk,elm,size(this_ji)
190      format('3XQ Indices: ',2i3,' representing pair ',2i3,' size: ',i3)
         if(addcat(this_ij, elm) .and. &
              .not.(elk.eq.cat1 .and. elm.eq.cat2)) then
! the .not. above to avoid duplicate ...
            if(verbose) write(*,200)elk,elm,nbin
200         format('3XQ cation pair ',2i3,' added to denominator ',i3)
            bfix%kvk_ijk=[bfix%kvk_ijk, ijklx(elk,elm,ia,ia)]
         else
            if(verbose) write(*,210)elk,elm,nbin
210         format('3XQ cation pair ',2i3,' already in denominator: ',i3)
         endif
      enddo mixed2c
   enddo mixed1c
!
   if(verbose) write(*,*)'Exit loop_all_ternaries',nbin,size(bfix%kvk_ijk)
   return
 end subroutine loop_all_ternaries

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable function addcat
!\begin{verbatim}
 logical function addcat(catlist, icat)
! to avoid adding the same cation twice in a varkappa
! This return TRUE if icat is NOT included in icat
   implicit none
   integer, dimension(:) :: catlist
   integer icat
!\end{verbatim}
   integer jj,kk
!   
   kk=size(catlist)
!   write(*,100)icat,kk,(catlist(jj),jj=1,kk)
   if(kk.eq.0) goto 900
   do jj=1,kk
      if(icat.eq.catlist(jj)) goto 1100
   enddo
900 continue
   addcat=.true.
!
1000 continue
!   write(*,1010)
   return
!
1100 continue
   write(*,1020)icat,jj,(catlist(jj),jj=1,kk)
1020 format('3XQ addcat supressed duplicate ',2i3,' array ',10i3)
   addcat=.false.
   goto 1000
 end function addcat

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable function addquad
!\begin{verbatim}
 logical function addquad(quadlist, jcat,vz)
! This return TRUE if the quad with cations jcat, vz not in quadlist
   implicit none
   integer, allocatable, dimension(:) :: quadlist
   integer jcat,vz,jj
!\end{verbatim}
   integer quad,ia
   ia=1
   addquad=.false.
   quad=ijklx(jcat,vz,ia,ia)
   do jj=1,size(quadlist)
      if(quad.eq.quadlist(jj)) goto 1000
   enddo
   addquad=.true.
1000 continue
   return
 end function addquad

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine calcasymvar
!\begin{verbatim}
 subroutine calcasymvar(phres,init)
! This must be called whenever the quad fractions has changed
! If init not 0, update varkappaij, xiij expressions etc for the whole system
!                and stores them in compvar(bin) datastructure
! if init=0 just calculate new values of vk_ij, xi_ij etc
! Currently programmed ONLY for a single anion
   implicit none
   integer init
   type(gtp_phase_varres), pointer :: phres
!\end{verbatim}
   integer i,j,ia,seq,initvk
! how to create xquad mm when we need a pointer to gtp_phase_varres?
!   type(gtp_equilibrium_data), pointer :: ceq
! attempt to move mqmqa variables into the mqmqa_var record
!   phres=>ceq%phase_varres(lokvar)
!   mqf=>phres%mqmqaf
!
!   if(.not.allocated(mqmqavar%xquad)) then
!      write(*,*)'3XQ No xquad array allocated'
!      goto 1000
!   endif
!   if(.not.allocated(mqmqavar%compvar)) then
!      write(*,*)'3XQ No compvar array allocated'
!      goto 1000
!   endif
!
!   write(*,*)'3XQ in calcasymvar',init
   ia=1
   seq=0
! if init=0 do not initita
   if(init.ne.0) initvk=0
! initiate all asymmetry 0, earlier in init_excess_asymm, line 3134
! Database may have set some asymmetries ....
!   do i=1,size(tersys)
!      write(*,17)'before',i,tersys(i)%el,tersys(i)%isasym,tersys(i)%asymm
!17    format('3XQ ',a,' varkappa1: ',i3,2x,3i3,2x,3i2,' "',a,'"')
!   enddo
!
! this loop should not always inititate all varkappa ....
!   write(*,*)'3XQ line 4441 replace call to varkapp1 in calcasymvar'
   do i=1,mqmqa_data%ncat-1
      do j=i+1,mqmqa_data%ncat
! seq specifies a binary set of elements
! results are stored in compvar(seq) for use in Gibbs energy calculations
         seq=seq+1
! asymmetry is KKK or Tx where x=1, 2 or 3
         if(mqmqder) write(*,*)'3XQ calcasymvar call varkappa1'
!         write(*,*)'3XQ call varkappa1',seq
! the 3rd argument 0 below means no asymmetry change or set all symmetrical
!         write(*,13)seq,initvk,tersys(1)%asymm
! call varkappa7 to to set vk, xi and y using quad fractions
! taking account of asymmetries
! varkappa1 no longer set expressions for asymmetries, moved to new_asymm
         call varkappa1(seq,phres,1)
      enddo
   enddo
!   do i=1,size(tersys)
!      write(*,17)'after',i,tersys(i)%el,tersys(i)%isasym,tersys(i)%asymm
!   enddo
! inside varkappa1 one adds quads to vk_ij and vk_ji and 
! if one has ijklx(vz1,vz1,ia,ia) in vk_ij and ijklx(vz2,vz2,ia,ia) in vk_ij
! then the %kvk_ij needs an additional ijkl(vz1,vz2,ia,ia)
! Check that here .... (this is due to bad initial programming)
!   write(*,790)1
!   mqf=>phres%mqmqaf
!   box%lastupdate=-1
!   write(*,*)'3XQ box%lastupdate: ',box%lastupdate
!   write(*,790)
!   if(box%lastupdate.ne.newXupdate) then
!      box%lastupdate=newXupdate
!      write(*,1001)box%seq,box%lastupdate,newXupdate
!1001  format('3XQ allinone record ',i3,' updated to new asymmetries ',i5)
!   else
!      write(*,*)'3XQ line 3707: mixed asymmetries added'
!   endif
!
!   write(*,*)'3XQ code below skipped as moved to varkappa1'
!^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
!
   return
 end subroutine calcasymvar

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!


!\addtotable subroutine init_symmetric_varkappa(phres)
!\begin{verbatim}
 subroutine init_symmetric_varkappa(phres,verbose)
! New routine initiate all varkappa as symmetric
!
   implicit none
   type(gtp_phase_varres), pointer :: phres
   logical verbose
!\end{verbatim}
   type(gtp_allinone), pointer :: box
   type(gtp_mqmqa_binary), pointer :: bfix
   type(gtp_mqmqa_var), pointer :: mqf
   integer seq,icat,jcat,mii,mij,mjj,ia
   
! anion
   ia=1
!
   mqf=>phres%mqmqaf
!   write(*,*)'3XQ init_symmetric_varkappa list varkappa:'
! loop for all vk_ij, where is box initiated?
! the varkappa records represent binaries but also include ternary asymmetries
   do seq=1,size(mqf%compvar)
! What is in box?
      box=>mqf%compvar(seq)
      bfix=>mqbinary(seq)
! Claude 2026.10.16: names and indices removed from the output, see list_compvar
      if(verbose) write(*,10)seq,trim(mqmqa_data%names_y_ik(bfix%cat1)),&
           trim(mqmqa_data%names_y_ik(bfix%cat2)),&
           bfix%cat1,bfix%cat2,-bfix%anion,&
           box%vk_ij,box%vk_ji,box%xi_ij,box%xi_ji
10    format('3XQ box:',i3,1x,2(a,', '),'" ',3i3,&
           ' vk: ',2(f10.6),', xi: ',2(f10.6))
! box%icat1, %icat2 are just sequential indices staring from 1 ???
! initiate symetric compvar(bin)%ivk etc.
      icat=bfix%cat1; jcat=bfix%cat2
      mii=ijklx(icat,icat,ia,ia)
      mij=ijklx(icat,jcat,ia,ia)
      mjj=ijklx(jcat,jcat,ia,ia)
      bfix%ivk_ij=[mii]; bfix%jvk_ji=[mjj]; bfix%kvk_ijk=[mij]
! to simplify handling derivatives the denominator is summed separately
      bfix%all_ijk=[mii, mjj, mij]
      bfix%ivk_ij=[mii]
      if(verbose) then
         if(allocated(bfix%ivk_ij)) then
            write(*,20)-size(bfix%ivk_ij),bfix%ivk_ij,-size(bfix%jvk_ji),&
                 bfix%jvk_ji,-size(bfix%kvk_ijk),bfix%kvk_ijk
20          format('3XQ ivk_ij mm:',20i3)
         else
            write(*,*)'3XQ line 5030 bfix%ivk_ij not allocated'
         endif
! Are the dxi_ij, dy_ik etc already initiated from database ??
!      write(*,*)'3XQ line 4698 dy_ik:',mqmqa_data%dy_ik
!      write(*,*)'3XQ line 4698 dxi_ij:',mqf%compvar(1)%dxi_ij
!......
      endif
   enddo
!   write(*,*)'3XQ initiated compvar'
   return
 end subroutine init_symmetric_varkappa

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine varkappa1
!\begin{verbatim}
 subroutine varkappa1(seq,phres,asymter)
! seq is an index of varkappa in mqf%compvar array of all varkappa
! asymter 
!
! This calculates the values of all varkappa, xi and y_ik from
! current set of quadfractions (the independent fraction variables)
!
! phres is pointer to gtp_phase_varres for the mqmqa phase
! should phres it be a pointer?  Does it matter?  It seems to work
!
! This routine should only be called after a change of asymmetries
! But that is just to speed up calculations and will be made later 
!
! ---------->>> removed function
! *** phres is called parres in calling routine
! asymter is the index of integer array, if zero set all symmetrical
!         if nonzero the asymmetric constituent ins already set in %asymm
!         %asymm is 'TKK' where positon of T is the assymmetric constituent
! in varkappa the cations are ordered (1,1) (1,2) ... (2,2) ... (n,n)
! in tersys the cations are ordered (1,2,3) (1,2,4) ... (2,3,4) ... (n-2,n-1,n)
! box is a record of the type(gtp_allinone)
! tersym is a structure with all combination of 3 cations for the asymmetries
! tersym(tt)%el(1) %el(2) and %el(3) are cation indices in the ternary
! tersym(tt)%isasym(1) %isasym(2) %isasym(3) is 0 or asymmetric cation index
! tersym(tt)%asymm is a 3 character variable of asymmetry like 'KTK' where
!   the position of T is the Toop cation, used in ternary_factor1
! this routine may initiate, calculate and store varkappa_ij, varkappa_ji, and
!    xi_ij and xi_ji for symmetric and asymmetric systems with Kohler/Toop
! It is programmed for a single anion and just for the MQMQX phase!
!
! It will inintiate all data in box if box%lastupdate neq newXupdate
!
! some initial thinking
! The quad indices are stored in ivk_ij, jvk_ji and kvk_ijk
!
!          \sum x_i    numerator           ivk_ij
! f=vk_i = --------- = ----------   = -------------------   \delta_mv=1 if m=k
!          \sum x_k    denominator    ivkij+jvkji+kvk_ijk
!
!           denominator*\delta_iv - numerator*\delta_ijkv
! df/dx_v = ---------------------------------------------   \delta_mv=1 if m=k
!                        denominator**2
! note value of numerator stored in vk_ij etc is already divided by denominator,
!                  \delta_iv       (numerator/denominator)*\delta_ijkv
! thus   df/dx_v = ------------  - -----------------------------------
!                   denominator             denominator
!
! many df/dx_v are zero ... trying to be smart? save only non-zero df/dx_v
!----------------------------------------------------------
! the arrays ivk_ij have only indices for the quads q they depend on
! vk_ij is the sum of those quads.  Many dvk_ij should be zero
! the denominator always depend on the same fractions as the numerator
! calculate the derivatives of all vk_ij, vk_ji with respect to quads
!
   implicit none
   integer seq,asymter
!   integer seq,asymter,new_toop!
   type(gtp_phase_varres), pointer :: phres
!\end{verbatim}

! replaced original i and j by icat and jcat below!!    integer i,j,ia,bin
!
! these are quad indices of i,i, i,j abd j,j
   integer ia
   type(gtp_allinone), pointer :: box
   type(gtp_mqmqa_binary), pointer :: bfix
   type(gtp_mqmqa_var), pointer :: mqf
!
! ia represent the single anion
! varkappa_ij and varkappa_ji are the 2 composition variables to be multiplied
! with a binary i-j parameter or ternary.  
! It is modified depending on the types of
! extrapolations for each ternary it is involved: Kohler or Toop.
! initially varkappaij=w_ii and varkappaji=w_jj and sum=w_ij 
!           for the Kohler (Muggianu not implemented)
! and nugamma is set to zero
! - if element i is Toop in j-i-v the w_iv is added to nugamma
! - if element j is Toop in i-j-v the w_jv is added to nugamma
! for those involved in asymmetric ternaries the divison must include \nu\gamma
! At the end both varkappaij and varkappaji are divided by sum where
!                                   sum = sum+varkappaij+varkappaji+\nu\gamma
! CHECK if \nu\gamma already included in sum ...
!
   integer i,ii,v,w,di,icat,jcat
   double precision varkappaij,varkappaji,sum,nugamma
   double precision sum1,sum2
! added nov 3/2025.  See this date below
! in mixnugamma all vz that have asymmetric ternary with icat or jcat are saved
! because their mixed quad fractions should be added to kvk_ijk
!   integer selectij,qz1,qz2,cloop
! mixed update
! If a binary i-j is part of 2 or more asymmetric ternaries i-j-\nu, i-j-\gamma
! the quad fraction w_\nu\gamma should be added to kvk_ijk (the denomonator)
! of kvk_ijk
! saving multiple asymmetrical cations for a binary
   integer, dimension(:), allocatable :: savenu
   integer, dimension(:), allocatable :: savegamma
! debug output
   integer nn1,nn2,nn3,nn4,nn5
!   character*3 nyasym
! local variables used for updating quad indices for iasymm, jasymm, etc
!    integer, dimension(:), allocatable :: vk_ij,vk_ji,vk_ijk,xi_ij,xi_ji
! all asymmetric quad indices needed are stored in each separate gtp_allinone
!    integer nvk_ij,nvk_ji,nvk_ijk,nxi_ij,nxi_ji
!
! how to create xquad mm when we need a pointer to gtp_phase_varres?
!   type(gtp_equilibrium_data), pointer :: ceq
! attempt to move mqmqa variables into the mqmqa_var record
!   ceq=>firsteq
!
!   write(*,*)'3XQ line 4970 calls to varkappa1 should be removed'
! varkappa1 is now modified and can be kept
!   write(*,407)1,vz,selectij,tersys(1)%el
!
!--------------------------------------------------------------------------
! *** This is the routine that calculates varkappa etc from OC constituent
!     fractions at each iteration
!--------------------------------------------------------------------------
!   
! Check if y_ik set ...!!!!
   mqf=>phres%mqmqaf
!   write(*,7)'3XQ line 5107 in varkappa1: ',seq,asymter,size(mqf%y_ik)
   if(asymter.ne.0) then
      if(mqmqder) write(*,2)asymter
2     format(/'3XQ in varkappa1, updating asymmetries: ',2i5)
!   else
!      write(*,1)
   endif
   if(seq.eq.1) then
! this is called for all compvar, for the first remove old savenu and savegamma
      if(allocated(savenu)) deallocate(savenu)
      if(allocated(savegamma)) deallocate(savegamma)
   endif
!   if(mqmqder) &
!        write(*,*)'3XQ line 4462 vk_ij, xi_ij and y_ik with new quad fracs'
!   write(*,*)'3XQ 4558',size(mqf%y_ik),mqmqa_data%ncat
!10 format(a,15(f8.5))
!
!   if(asymter.eq.0) then
! if asymter is 0 there is no need to update expressions for y_ik, vk_ij etc
!      if(seq.eq.0) then
!         write(*,*)'3XQ illegal seq and asymter in varkappa1:',seq,asymter
!         gx%bmperr=4900; goto 1000
!      else
!         write(*,*)'3XB line 4811 create datastructure for varkappa ',seq
!         goto 13
!      endif
! Here all ivk_ij etc have been initiated, we need just calculate vk_ij etc
! That is made from label 600 so we inita
!      cloop=1
!      box=>mqf%compvar(cloop)
!     write(*,*)'3XQ calculate using saved box(i)%ivk_ij data structures',cloop
! This is when box% and box%ivk_ij(... are allocated and fractios calculated
! at label 600 we can calculate values of vk_ij using stored ivk_ij, jvk_ij etc
!      goto 600
!   goto 1000
!----------------------------------------------------------------------   
!
!   write(*,*)'3XQ initiate the data structures for vk_ij etc.',asymter
!
! 2026.04.08: When a ternary asymmetry is changed, all varkappa must be updated
! A ternary asymmetri can be KKK, TKK, KTK or KKT where the asymmetric
! constituent is the first, second or third constituent.
! I do not remember how this is indicated in the loop below   
! But obviously there is some error as KTK and KKT is not registered correctly
! I do not remember how one identifies the asymmetric constituent below
!
!   write(*,10)'3XQ line 3731 y_ik:',(mqf%y_ik(v),v=1,mqmqa_data%ncat)
!
  if(.not.allocated(mqf%compvar)) then
     write(*,*)'3XQ line 3076 in varkappa: compvar not allocated, problems'
     gx%bmperr=4399; goto 1000
!   else
!      write(*,*)'3XQ varkappa allocated OK'
   endif
!   write(*,407)2,vz,selectij,tersys(1)%el
!
! seq is a compvar structure for vk_ij and xi_ij
! it has 2 cations and the loop below goes through att ternaries where
! there are ternary asymmetries.  This should be rearranged 
! to loop though all ternaries and set appropriate vk_ij equations.
!
! But that is for later ... on step at a time
!
! Set cloop=0 to prevent looping back for next varkappa
!   cloop=0
! varkappa seems to initiat ivk_ij etc at each calculation! waste of CPU
! content of box will be allocated below using the [ ... ] notation
!   write(*,*)
   box=>mqf%compvar(seq)
   bfix=>mqbinary(seq)
! icat and jcat represent cations ... duplicated here (and many other places)
   icat=bfix%cat1
   jcat=bfix%cat2
   ia=bfix%anion
!   write(*,8)seq,size(box%ivk_ij),size(box%jvk_ji),size(box%kvk_ijk)
!   write(*,'(a,4i4,5x,a)')'3XQ varkappa1 line 4267: ',seq,icat,jcat,ia
! the xquad values i,j and j,i are the same but for varkappa they are different
   if(icat.gt.jcat) then
      write(*,3)icat,jcat
3     format(/'In varkappa1: wrong order of elements ',2i4)
      stop
   endif
!--------------------- 
!
   if(allocated(bfix%ivk_ij)) goto 600
!
   write(*,*)'3XQ vk_ij, vk_ji etc not allocated!'
! a lot of old code to initiate and modify vk_ij removed here .........
   stop
!
600 continue
!
!--------------------------------------------------------------------
! Below arrays box%ivk_ij, box%jvk_ji, box%dxi_ij are used to
! calculate \varkappa and \xi and their derivatives
!--------------------------------------------------------------------
!
! Now use the structures ivk_ij, jvk_ji, kvk_ijk and dxi_ij, dxi_ji
!   write(*,*)'3XQ in varkappa1 line 3900',allocated(box%ivk_ij),&
!        allocated(box%dvk_ij)
! if seq nonzero we have just set indices for asymmetry etc in %ivk_ij etc
! if seq=0 we must loop for cloop box using saved %ivk_ij indices
! incrementing cloop and return to label 600 until all done
   varkappaij=0.0d0; varkappaji=0.0d0; sum=0.0d0; nugamma=0.0d0
   do ii=1,size(bfix%ivk_ij)
      varkappaij=varkappaij+mqf%xquad(bfix%ivk_ij(ii))
!       write(*,697)'ivk_ij',ii,box%ivk_ij(ii),varkappaij,xquad(box%ivk_ij(ii))
   enddo
   do ii=1,size(bfix%jvk_ji)
      varkappaji=varkappaji+mqf%xquad(bfix%jvk_ji(ii))
!       write(*,697)'jvk_ji',ii,box%jvk_ji(ii),varkappaji,xquad(box%jvk_ji(ii))
   enddo
   do ii=1,size(bfix%kvk_ijk)
      sum=sum+mqf%xquad(bfix%kvk_ijk(ii))
!       write(*,697)'sum',ii,box%kvk_ijk(ii),sum,xquad(box%kvk_ijk(ii))
   enddo
! all quad indices
!    write(*,696)' all_ijk: ',box%all_ijk
   sum=sum+varkappaij+varkappaji+nugamma
!    write(*,601)sum,nugamma
! save normalized values and save also sum for use with derivatives
! at initiation sum=0.0, fix that
   if(sum.eq.0.0d0) sum=1.0d0
   box%vk_ij=varkappaij/sum
   box%vk_ji=varkappaji/sum
! Claude 2026.10.12: new values, the derivatives must be calculated again
   box%dvkdone=.false.
! the denominantor needed for derivatives
!    write(*,605)' vk_ij and vk_ji: ',box%vk_ij,box%vk_ji
! and the derivatives ....
!
! Here the asymmetric contributions to vk should be added
!   write(*,666)seq,size(box%ivk_ij),size(box%jvk_ji),size(box%kvk_ijk),&
!        box%vk_ij,box%vk_ji
!
! DERIVATIVES MISSING?
!
! Values of xi_ij and y_ik can be calculated without looping
!
! Calculating all mqf%y_ik values from xquad
   do v=1,mqmqa_data%ncat
      mqf%y_ik(v)=0.0d0
      do w=1,mqmqa_data%nquad
         mqf%y_ik(v)=mqf%y_ik(v)+mqmqa_data%dy_ik(v,w)*mqf%xquad(w)
      enddo
   enddo
!
! Calculation of xi_ij using dxi YES here box%xi_ij are calculated
!
   sum1=0.0d0; sum2=0.0d0
   do di=1,mqmqa_data%nquad
      sum1=sum1+bfix%dxi_ij(di)*mqf%xquad(di)
      sum2=sum2+bfix%dxi_ji(di)*mqf%xquad(di)
   enddo
   box%xi_ij=sum1
   box%xi_ji=sum2
! Hm, w_ij and w_ji are almost constants as they represent amount of cations
!   write(*,55)box%xi_ij,box%xi_ji,(mqf%xquad(di),di=1,mqmqa_data%nquad)
55 format('3XQ line 4422 xi_ij:',2f7.4,10f7.4)
!
! debug output, ivk_ij, jvk_ji, kvk_ijk, dxi_ij, dxi_ji ---------------------
!    
   if(mqmqdebug .or. mqmqxcess) then
      nn1=size(bfix%ivk_ij); nn2=size(bfix%jvk_ji); nn3=size(bfix%kvk_ijk)
      nn4=mqmqa_data%nquad; nn5=mqmqa_data%nquad;
      write(*,700)2,nn1,nn2,nn3,nn4,nn5,nugamma
700   format('3XQ Sizes: ',i1,': ',5i3,1pe12.4)
      write(*,710)'ivk_ij  ',(bfix%ivk_ij(i),i=1,nn1)
      write(*,710)'jvk_ji  ',(bfix%jvk_ji(i),i=1,nn2)
      write(*,710)'kvk_ijk ',(bfix%kvk_ijk(i),i=1,nn3)
      write(*,709)'dxi_ij  ',(bfix%dxi_ij(i),i=1,nn4)
      write(*,709)'dxi_ji  ',(bfix%dxi_ji(i),i=1,nn5)
709   format('Factors ',a,': ',10f6.3)
710   format('Quad in ',a,': ',5i4)
!
      write(*,607)3,box%vk_ij,box%vk_ji
607   format('Current values of vk_ij, vk_ji ',i2,2x,2(1pe15.5))
   endif
! end debug output ----------------------------------------------------------
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!    
! this code use the updated data structure to calculate quickly
! This should be called by set constitution!!
!   write(*,*)'In varkappa1 calling dexcess_dq to allocate and set %dvk_ij?'
!

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!    
!
1000 continue
   if(mqmqder) write(*,*)'3XQ Leaving varkappa1'
!   write(*,*)'3XQ Leaving varkappa1'
   return
 end subroutine varkappa1

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine set_ternary_asymmetry_tdb
!\begin{verbatim}
 subroutine set_ternary_asymmetry_tdb(line)
   implicit none
   character*(*) line
! The phase name is extracted as first text on line
! This is used for TYPE_DEF when asymmetries are read from a TDB file 
! to set asymmetries in a text
!\end{verbatim}
!
   type(gtp_equilibrium_data), pointer :: ceq
   type(gtp_phase_varres), pointer :: phres
!   type(gtp_mqmqa_var), pointer :: mqf
!
   integer i,ip,iq
   integer iph,ics,lokph
   character phase*24
!
   ip=0
   call getext(line,ip,2,phase,' ',iq)
!   write(*,5)trim(phase)
!   if(mqmqdebug) write(*,10)trim(line)
!   write(*,*)'3E set_ternary_asymmetry to be fixed'
! extract constituent indices and call setsym'
! text is extacted from frist nonblank position ip to first space
! first the phase, then 3 constituents finally the asymcode
!
!   write(*,20)trim(phase),iq,ip
   if(phase(1:1).ne.' ') then
      call find_phase_by_name(phase,iph,ics)
      if(gx%bmperr.ne.0) then
         write(*,21)trim(phase)
21       format('3XQ Ternary asymmetries for phase "',a,&
              '" ignored as phase not selected')
         gx%bmperr=0
         goto 1000
      endif
!      write(*,*)'3XQ Found phase ',iph
! Claude 2026.10.31: test that the phase has the MQMQA model, not that
! its name starts with MSCL (Nathalie's liquid is called SOLUSOLN)
      lokph=phases(iph)
      if(.not.btest(phlista(lokph)%status1,PHMQMQA)) then
         write(*,*)'3XQ skipping asymmetries of non-MQMQA phase ',trim(phase)
         goto 1000
      endif
! Claude 2026.11.06: with several anions only the GROUPS format is used,
! stored by mqmqa_groups2 for mqmqa_excess2
      if(mqmqa_data%nan.ge.2) then
         i=index(line,'GROUPS')
         if(i.gt.0) then
            call mqmqa_groups2(line(i+6:))
         else
            write(*,22)trim(phase)
22          format('3XQ Ternary asymmetries for phase "',a,'" ignored,',&
                 ' with several anions only GROUPS can be used')
         endif
         goto 1000
      endif
   else
      write(*,*)'3XQ No phase name in set_ternary_asymmetry, skipping'
      goto 1000
   endif
!
!10 format('3XQ line 5934 gtp3E calls set_ternary_asymmetry for phase: ',a)
! from iph we must find phres ... iph same as lokph?
!
!   length=len_trim(line)
!   write(*,22)trim(phase),iph,length
! we have to extract the 3 constituents for each asymmetry and check
! if they are entered
!   write(*,31)line(ip:length)
!
! double sigh
! phres not allocated yet ............................... ????
!   write(*,*)'3XQ looking for phase link',iph
!   lokcs=phasetuple(iph)%lokvares
   ceq=>firsteq
! safer way to find phres ....
   i=1
7  continue
      i=i+1
!      write(*,*)'3XQ looking for phres',i,iph
      phres=>ceq%phase_varres(i)
!      write(*,*)'3XQ looking for phres',i,iph,phres%phlink
      if(phres%phlink.ne.iph) goto 7
!      write(*,*)'3XQ found phase ',iph
!----------------------------------------------------      
!>>>>>>>>>>>>>>>>>> crash here
!   phres=>ceq%phase_varres(lokcs)
!   write(*,*)'3XQ found phres '
!   mqf=>phres%mqmqaf
!   write(*,*)'3XQ found mqf '
!
! what we can do is to save the line with asymmetries to be processed later
!   write(*,*)'3XQ store the asymmetry line in the mqmqa_data%tdbasymmetries'
! the phase name is first in the line and it is terminated by "!"
! maybe several phases will be appended?
! SKIP THIS
!   if(allocated(mqmqa_data%tdbasymmetries)) then
!      write(*,*)'3XQ tdbasymmetries already allocated, IGNORE!'
!   else
!      mqmqa_data%tdbasymmetries=trim(line)//' !'
!      write(*,41)mqmqa_data%tdbasymmetries
!   endif
!
  i=len_trim(line)  
!  write(*,*)'3XQ call set_tdbasymmetries'
! skip phase name in list
   call set_tdbasymmetries(phres,line(ip:i))
!
1000 continue
   return
 end subroutine set_ternary_asymmetry_tdb

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine set_tdbasymmetries
!\begin{verbatim}
 subroutine set_tdbasymmetries(phres,line)
! hande tdb asymmetries stored in mqmqa_data%tdbasymmetries
   implicit none
   type(gtp_phase_varres), pointer :: phres
   character line*(*)
!\end{verbatim}
   character asymcode*6,ocasym*3,const*24,ch1*1
   type(gtp_mqmqa_var), pointer :: mqf
   integer ip,jj,qq,asp,spord(3),selected,toop,length,kkp,asymter
   logical verbose
! Claude 2026.10.13: for checking the asymmetry code and sorting the quads
   integer ntoop,it,itmp,kk
!
!   write(*,*)'3XQ in set_tdbasymmetries extracting TDB asymmetries'
!
   mqf=>phres%mqmqaf
   if(.not.allocated(mqmqa_data%names_y_ik)) then
      write(*,*)'3XQ names_y_ik not allocated'
      stop
   endif
!------------------------------------------------------------

! there must be something which must be initiated before this routine ???
!   verbose=.false.
   verbose=mqverbose
!
! it seems this routine should inititae symmetric compvar
   call init_symmetric_varkappa(phres,verbose)
! Claude 2026.10.18: with less than 3 cations there are no ternaries and
! tersys is not allocated (size of unallocated array crashed with 2 cations)
   if(.not.allocated(tersys)) goto 1000
!
!   write(*,*)'3XQ listing of vk_ij, vk_ji'
!   call list_compvar(phres)

!------------------------------------------------------------
! Claude 2026.10.16: new format with chemical groups and exceptions
   ip=1
   if(.not.eolch(line,ip)) then
! Claude 2026.10.31: len check, a short line crashed with -fbounds-check
      if(len(line).ge.ip+6 .and. line(ip:min(len(line),ip+6)).eq.'GROUPS ') then
         call set_tdbgroups(phres,line(ip+7:),verbose)
         goto 1000
      endif
   endif
   length=len_trim(line)
!   write(*,10)length,trim(line)
!
!...extract from line sequences of 3 constituents followed by an asymmetry code
! the names of the "real" w_ii constituents are in mqf%names_y_ik !!!
!   write(*,88)(trim(mqf%names_y_ik(jj)),jj=1,size(mqf%names_y_ik))
   ip=1
   extractasym: do while(ip.lt.length)
! typically  MG/CL NA/CL CE/CL T1T1K ..... loop 3 times for species
      kkp=ip
      spord=0
      selected=0
!      write(*,90)kkp
      searchfor3: do asp=1,3
         if(eolch(line,ip)) exit extractasym
         if(line(ip:ip).eq.'!') exit extractasym
! extract name of species from line
         call skip_2_name(line,ip,const,1,ch1)
         if(const(1:1).eq.'!') then
            write(*,*)'3XQ found terminating character'
            exit extractasym
         endif
!         write(*,91)ip,const
         nameok: do jj=1,size(mqmqa_data%names_y_ik)
            qq=index(mqmqa_data%names_y_ik(jj),'-Q')-1
!            write(*,93)const(1:qq),mqf%names_y_ik(jj)(1:qq)
            if(mqmqa_data%names_y_ik(jj)(1:qq).eq.const(1:qq)) then
               selected=selected+1
               spord(selected)=jj
!               write(*,96)asp,spord
               cycle searchfor3
            endif
         enddo nameok
      enddo searchfor3
! always extract asymmetry code, can be T1T1K or TKK, take it letter by letter
      call skip_2_name(line,ip,asymcode,1,ch1)
!      write(*,*)'3XQ asymcode: "',asymcode,'"',ip
      if(selected.ne.3) then
!         write(*,222)line(kkp:ip),ip,spord
      else
! decode asymmetry only if all 3 constituents selected
! Claude 2026.10.13: OC allows only one Toop cation per ternary.
! A 3 letter code like KTK has T at the position of the Toop cation,
! a 5 letter code like T2KT2 has the position as a digit after each T.
! toop=0 means symmetric (Kohler), new_ternary_asym then removes asymmetry
         toop=0
         ntoop=0
         if(len_trim(asymcode).eq.3) then
            do jj=1,3
               if(asymcode(jj:jj).eq.'T') then
                  ntoop=ntoop+1
                  if(toop.eq.0) toop=jj
               endif
            enddo
         else
            do jj=1,len_trim(asymcode)-1
               if(asymcode(jj:jj).eq.'T') then
                  it=index('123',asymcode(jj+1:jj+1))
                  if(it.eq.0) then
                     write(kou,224)trim(asymcode),line(kkp:ip)
224                  format('3XQ Illegal asymmetry code ',a,' ignored: ',a)
                     cycle extractasym
                  endif
                  if(toop.eq.0) then
                     toop=it; ntoop=1
                  elseif(it.ne.toop) then
                     ntoop=ntoop+1
                  endif
               endif
            enddo
         endif
         if(ntoop.gt.1) then
            write(kou,225)trim(asymcode),toop,line(kkp:ip)
225         format('3XQ Only one Toop cation allowed, code ',a,&
                 ' uses cation ',i1,': ',a)
         endif
         ocasym='KKK'
         if(toop.gt.0) ocasym(toop:toop)='T'
! if selected=3 then all 3 asymmetric quads are constituents
! we have found 3 species names and checked if they are constituents
         write(*,223)line(kkp:ip),ip,spord,toop,ocasym
223      format('3XQ Asymmetri by TDB: "',a,'" ',i4,3x,3i3,3x,i2,2x,a)
!         write(*,38)selected,spord,asymcode
! make sure spord(1..3) are in increasing order (bubbelsort)
! Claude 2026.10.13: sort instead of stop, the Toop position follows
         do jj=1,2
            do kk=1,3-jj
               if(spord(kk).gt.spord(kk+1)) then
                  itmp=spord(kk); spord(kk)=spord(kk+1); spord(kk+1)=itmp
                  if(toop.eq.kk) then
                     toop=kk+1
                  elseif(toop.eq.kk+1) then
                     toop=kk
                  endif
               endif
            enddo
         enddo
! we have to find this ternary in tersys
! tersys has the ternaries ordered
!  1 2 3;  1 2 4;  1 3 4; 2 3 4;  with 1, 2, 3, 4 in the order of names_y_ik
! loop tersys until we find the one with spord(1..3)
         asymter=0
         tloop: do jj=1,size(tersys)
!            write(*,300)jj,tersys(jj)%el
            if(tersys(jj)%el(1).eq.spord(1) .and. &
                 tersys(jj)%el(2).eq.spord(2) .and. &
                 tersys(jj)%el(3).eq.spord(3)) then
               asymter=jj
            endif
         enddo tloop
         if(asymter.eq.0) then
            write(kou,226)line(kkp:ip)
226         format('3XQ Ternary not found, asymmetry ignored: ',a)
            cycle extractasym
         endif
! this is the asymmetrical ternary
!         write(*,*)'3XQ set ternary asymmetric: ',asymter,toop
! Something must be initiated before we can add a ternary asymmetry, what?
! the call to new_ternary_asym has asymter as index of ternary
         if(verbose) write(*,*)'3XQ calling new_ternary_asym'
         call new_ternary_asym(asymter,toop,phres,verbose)
         if(verbose) write(*,*)'3XQ back from new_ternary_asym'
      endif
! continue extract ternary asymmetries
!      write(*,*)'3XQ at position ',ip,' in line'
!      read(*,101)ch1
   enddo extractasym
!
!
   goto 1000
!   
1000 continue
   if(mqverbose) write(*,*)'3XQ Exit from set_tdbasymmetries'
   return
 end subroutine set_tdbasymmetries

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine set_tdbgroups
!\begin{verbatim}
 subroutine set_tdbgroups(phres,line,verbose)
! Claude 2026.10.16: ternary asymmetries from chemical groups and exceptions
! in the TDB file, similar to the DAT file:
!   TYPE_DEFINITION 0 GES A_P_D MSCL TERNARY
!     GROUPS NA K LI ; MG CA ; ...
!     EXCEPTIONS MG:NA,K NA,MG,U2 ... !
! GROUPS: cation names, groups separated by ;
! In a ternary where exactly two cations are in the same group the third
! is the Toop cation, otherwise the ternary is symmetric (Kohler).
! EXCEPTIONS: X:A,B means X is Toop cation in X-A-B,
!             A,B,C means A-B-C is symmetric (Kohler)
! An exception replaces the group rule.  Names which are not constituents
! are ignored as some elements may not be selected.
! Claude 2026.10.21: also Nathalie's format, the anions after / at the end
! of GROUPS and the anion after each exception:
!     GROUPS NA K LI ; MG CA ; ... ; / CL I ;
!     EXCEPTIONS MG;NA,K/CL NA,MG,U2/CL ... !
! X;A,B is the same as X:A,B.  An exception for another anion is ignored,
! an exception without anion is for all anions.
   implicit none
   type(gtp_phase_varres), pointer :: phres
   character line*(*)
   logical verbose
!\end{verbatim}
   type(gtp_mqmqa_var), pointer :: mqf
   integer, allocatable :: grp(:),ttoop(:),listed(:)
   integer ncat,ngrp,ip,jj,kk,k1,k2,ic,nc,toop,itmp,asymter,nasym
   integer spord(3),ignored
   character token*80,cname(3)*24,anion*24
   logical exceptions,anions,lastsemi
!
   mqf=>phres%mqmqaf
   ncat=size(mqmqa_data%names_y_ik)
! the anion of the phase, names_y_ik are like MG/CL-Q
   anion=mqmqa_data%names_y_ik(1)(index(mqmqa_data%names_y_ik(1),'/')+1:)
   kk=index(anion,'-')
   if(kk.gt.0) anion(kk:)=' '
   anions=.FALSE.
   lastsemi=.FALSE.
   allocate(grp(ncat))
   grp=0
   ngrp=1
   ignored=0
   exceptions=.FALSE.
   ip=1
!---------------------------------- groups
   groups: do while(next_asymtoken(line,ip,token,.TRUE.))
      if(token.eq.'EXCEPTIONS') then
         exceptions=.TRUE.
         exit groups
      elseif(anions) then
! the anion group ends with ; the anion names are not used
         if(token.eq.';') anions=.FALSE.
      elseif(token(1:1).eq.'/') then
! no new cation group after the ; before /
         if(lastsemi) ngrp=ngrp-1
         anions=.TRUE.
      elseif(token.eq.';') then
         ngrp=ngrp+1
         lastsemi=.TRUE.
         cycle groups
! Claude 2026.10.28: a typo like "U2 U3Q: U ;" made U3Q: an unknown name
! which was silently ignored and U was put in the same group as U2
      elseif(scan(token,':,').gt.0) then
         write(kou,105)trim(token)
105      format('3XQ Error in GROUPS, illegal character in "',a,&
              '", separate groups with ;')
      else
         ic=tdbcation(token)
         if(ic.eq.0) then
            ignored=ignored+1
         elseif(grp(ic).ne.0) then
            write(kou,100)trim(token)
100         format('3XQ Cation ',a,' in more than one group, ignored')
         else
            grp(ic)=ngrp
         endif
      endif
      lastsemi=.FALSE.
   enddo groups
! a cation not in any group is placed in a group of its own
   do ic=1,ncat
      if(grp(ic).eq.0) then
         ngrp=ngrp+1
         grp(ic)=ngrp
         write(kou,110)trim(mqmqa_data%names_y_ik(ic))
110      format('3XQ Warning, ',a,' not in any chemical group')
      endif
   enddo
! Claude 2026.11.09: keep the groups and exceptions for SAVE TDB and listing
   if(allocated(mqmqa_data%catgroup)) deallocate(mqmqa_data%catgroup)
   if(allocated(mqmqa_data%excat)) deallocate(mqmqa_data%excat)
   allocate(mqmqa_data%catgroup(ncat),mqmqa_data%excat(5,100))
   mqmqa_data%catgroup=0; mqmqa_data%excat=0; mqmqa_data%nexc=0
   do ic=1,ncat
      if(listindex(ic).gt.0) mqmqa_data%catgroup(listindex(ic))=grp(ic)
   enddo
!---------------------------------- the group rule for all ternaries
   allocate(ttoop(size(tersys)))
   allocate(listed(size(tersys)))
   listed=0
   do jj=1,size(tersys)
      k1=grp(tersys(jj)%el(1))
      k2=grp(tersys(jj)%el(2))
      kk=grp(tersys(jj)%el(3))
      ttoop(jj)=0
      if(k1.eq.k2 .and. kk.ne.k1) then
         ttoop(jj)=3
      elseif(k1.eq.kk .and. k2.ne.k1) then
         ttoop(jj)=2
      elseif(k2.eq.kk .and. k1.ne.k2) then
         ttoop(jj)=1
      endif
   enddo
!---------------------------------- exceptions
   if(exceptions) then
      except: do while(next_asymtoken(line,ip,token,.FALSE.))
! X:A,B or A,B,C or X;A,B optionally followed by /anion
         kk=index(token,'/')
         if(kk.gt.0) then
            if(token(kk+1:).ne.anion) then
               ignored=ignored+1
               cycle except
            endif
            token(kk:)=' '
         endif
         toop=0
         kk=index(token,':')
         if(kk.eq.0) kk=index(token,';')
         if(kk.gt.0) then
            toop=1
            token(kk:kk)=','
         endif
         k1=index(token,',')
         k2=index(token(k1+1:),',')+k1
         if(k1.le.1 .or. k2.le.k1+1 .or. k2.ge.len_trim(token) .or. &
              index(token(k2+1:),',').gt.0) then
            write(kou,200)trim(token)
200         format('3XQ Illegal ternary exception ignored: ',a)
            cycle except
         endif
         cname(1)=token(1:k1-1)
         cname(2)=token(k1+1:k2-1)
         cname(3)=token(k2+1:)
         do nc=1,3
            spord(nc)=tdbcation(cname(nc))
            if(spord(nc).eq.0) then
               ignored=ignored+1
               cycle except
            endif
         enddo
! sort the cations, the Toop position follows
         do jj=1,2
            do kk=1,3-jj
               if(spord(kk).gt.spord(kk+1)) then
                  itmp=spord(kk); spord(kk)=spord(kk+1); spord(kk+1)=itmp
                  if(toop.eq.kk) then
                     toop=kk+1
                  elseif(toop.eq.kk+1) then
                     toop=kk
                  endif
               endif
            enddo
         enddo
         asymter=0
         do jj=1,size(tersys)
            if(tersys(jj)%el(1).eq.spord(1) .and. &
                 tersys(jj)%el(2).eq.spord(2) .and. &
                 tersys(jj)%el(3).eq.spord(3)) then
               asymter=jj
               exit
            endif
         enddo
         if(asymter.eq.0) then
            write(kou,210)trim(token)
210         format('3XQ Ternary not found, exception ignored: ',a)
         elseif(listed(asymter).ne.0) then
            write(kou,220)trim(token)
220         format('3XQ Ternary exception given twice, second ignored: ',a)
         else
            listed(asymter)=1
            ttoop(asymter)=toop
! Claude 2026.11.09: for the listing, cations in the order of cat2species
            if(mqmqa_data%nexc.lt.size(mqmqa_data%excat,2)) then
               mqmqa_data%nexc=mqmqa_data%nexc+1
               do nc=1,3
                  mqmqa_data%excat(nc,mqmqa_data%nexc)=listindex(spord(nc))
               enddo
               if(toop.gt.0) mqmqa_data%excat(4,mqmqa_data%nexc)=&
                    listindex(spord(toop))
            endif
         endif
      enddo except
   endif
!---------------------------------- set the asymmetries
   nasym=0
   do jj=1,size(tersys)
      if(ttoop(jj).gt.0) then
         nasym=nasym+1
         if(verbose) write(*,300)jj,tersys(jj)%el,ttoop(jj)
300      format('3XQ Asymmetry by groups: ',i6,3x,3i3,3x,i2)
         call new_ternary_asym(jj,ttoop(jj),phres,verbose)
      endif
   enddo
   write(kou,310)ngrp,count(listed.ne.0),nasym,size(tersys)
310 format('3XQ Chemical groups: ',i2,', exceptions: ',i3,&
         ', asymmetric ternaries: ',i3,' of ',i5)
   if(verbose .and. ignored.gt.0) write(*,320)ignored
320 format('3XQ ',i5,' names ignored as not constituents')
   deallocate(grp,ttoop,listed)
   return
 contains
!
!\begin{verbatim}
   logical function next_asymtoken(text,jp,tok,semi)
! extract next token separated by spaces, if semi is TRUE ; is a token
! by itself, otherwise part of a token, returns .FALSE. at the end or at !
   character text*(*),tok*(*)
   integer jp,jq
   logical semi
!\end{verbatim}
   tok=' '
   next_asymtoken=.FALSE.
   do while(jp.le.len_trim(text))
      if(text(jp:jp).ne.' ') exit
      jp=jp+1
   enddo
   if(jp.gt.len_trim(text)) return
   if(text(jp:jp).eq.'!') return
   if(semi .and. text(jp:jp).eq.';') then
      tok=';'
      jp=jp+1
   else
      jq=jp
      do while(jq.le.len_trim(text))
         if(text(jq:jq).eq.' ' .or. text(jq:jq).eq.'!' .or. &
              (semi .and. text(jq:jq).eq.';')) exit
         jq=jq+1
      enddo
      tok=text(jp:jq-1)
      jp=jq
   endif
   next_asymtoken=.TRUE.
   end function next_asymtoken
!
!\begin{verbatim}
   integer function tdbcation(cat)
! index in names_y_ik of a cation, the names_y_ik are like MG/CL-Q
   character cat*(*)
!\end{verbatim}
   integer jc,js
   tdbcation=0
   do jc=1,size(mqmqa_data%names_y_ik)
      js=index(mqmqa_data%names_y_ik(jc),'/')
      if(js.le.1) cycle
      if(mqmqa_data%names_y_ik(jc)(1:js-1).eq.cat) then
         tdbcation=jc
         return
      endif
   enddo
   end function tdbcation
!
!\begin{verbatim}
   integer function listindex(ic)
! index in cat2species (used in the listing) of cation ic in names_y_ik
   integer ic
!\end{verbatim}
   integer jc,js
   listindex=0
   js=index(mqmqa_data%names_y_ik(ic),'/')
   do jc=1,size(mqmqa_data%cat2species)
      if(splista(mqmqa_data%cat2species(jc))%symbol.eq.&
           mqmqa_data%names_y_ik(ic)(1:js-1)) then
         listindex=jc
         return
      endif
   enddo
   end function listindex
!
 end subroutine set_tdbgroups

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine mqmqa_write_groups
!\begin{verbatim}
 subroutine mqmqa_write_groups(lut)
! Claude 2026.11.09: used by SAVE TDB to write the ternary asymmetries as
!     GROUPS NA K ; U2 U3Q ; U ; / CL ;
!     EXCEPTIONS U2:NA,K NA:U2,U3Q ...
! which is the syntax read by set_tdbgroups and mqmqa_groups2.
! With one anion the EXCEPTIONS are the ternaries where the group rule differs
! from the current asymmetry, so a change by AMEND PHASE ... ASYMMETRIES is
! also saved.  A phase read without groups has each cation in its own group
! and all its asymmetric ternaries are exceptions.  With several anions
! the groups and exceptions from the database are written.
   implicit none
   integer lut
!\end{verbatim}
   integer nc,na,ic,ia,g,e,jj,kk,toop,rule,k1,k2,k3,ip,jc
   integer, allocatable :: grp(:)
   character(len=24), allocatable :: cn(:),an(:)
   character line*78
   logical first,several
!
   several=mqmqa_data%nan.ge.2
   if(several) then
      nc=mqmqa_data%ncon1
      na=mqmqa_data%ncon2
      allocate(cn(nc),an(na),grp(nc))
      do ic=1,nc
         cn(ic)=splista(mqmqa_data%cat2species(ic))%symbol
      enddo
      do ia=1,na
         an(ia)=splista(mqmqa_data%an2species(ia))%symbol
      enddo
      grp=mqmqa_data%catgroup
   else
! the cations in tersys are the indices in names_y_ik which are like MG/CL-Q
      nc=size(mqmqa_data%names_y_ik)
      na=1
      allocate(cn(nc),an(na),grp(nc))
      do ic=1,nc
         kk=index(mqmqa_data%names_y_ik(ic),'/')
         cn(ic)=mqmqa_data%names_y_ik(ic)(1:kk-1)
         an(1)=mqmqa_data%names_y_ik(ic)(kk+1:)
         grp(ic)=ic
      enddo
      kk=index(an(1),'-')
      if(kk.gt.0) an(1)(kk:)=' '
      if(allocated(mqmqa_data%catgroup)) then
! a cation not found keeps a group number of its own
         grp=grp+maxval(mqmqa_data%catgroup)
         do ic=1,nc
            do jc=1,size(mqmqa_data%cat2species)
               if(splista(mqmqa_data%cat2species(jc))%symbol.eq.cn(ic)) &
                    grp(ic)=mqmqa_data%catgroup(jc)
            enddo
         enddo
      endif
   endif
!------------------------------- the groups
   line=' '
   ip=6
   call put('GROUPS')
   first=.TRUE.
   do g=1,maxval(grp)
      if(.not.any(grp.eq.g)) cycle
      if(.not.first) call put(';')
      first=.FALSE.
      do ic=1,nc
         if(grp(ic).eq.g) call put(cn(ic))
      enddo
   enddo
   call put(';')
   call put('/')
   if(several) then
      first=.TRUE.
      do g=1,maxval(mqmqa_data%angroup)
         if(.not.any(mqmqa_data%angroup.eq.g)) cycle
         if(.not.first) call put(';')
         first=.FALSE.
         do ia=1,na
            if(mqmqa_data%angroup(ia).eq.g) call put(an(ia))
         enddo
      enddo
   else
      call put(an(1))
   endif
   call put(';')
!------------------------------- the exceptions
   first=.TRUE.
   if(several) then
      do e=1,mqmqa_data%nexc
         call one_exception(mqmqa_data%excat(1,e),mqmqa_data%excat(2,e),&
              mqmqa_data%excat(3,e),mqmqa_data%excat(4,e),&
              mqmqa_data%excat(5,e))
      enddo
   else
      do jj=1,size(tersys)
         k1=grp(tersys(jj)%el(1))
         k2=grp(tersys(jj)%el(2))
         k3=grp(tersys(jj)%el(3))
         rule=0
         if(k1.eq.k2 .and. k3.ne.k1) then
            rule=3
         elseif(k1.eq.k3 .and. k2.ne.k1) then
            rule=2
         elseif(k2.eq.k3 .and. k1.ne.k2) then
            rule=1
         endif
         toop=0
         do kk=3,1,-1
            if(tersys(jj)%isasym(kk).gt.0) toop=kk
         enddo
         if(toop.eq.rule) cycle
         if(toop.eq.0) then
            call one_exception(tersys(jj)%el(1),tersys(jj)%el(2),&
                 tersys(jj)%el(3),0,0)
         else
! the Toop cation first, then the other two
            k1=tersys(jj)%el(toop)
            k2=tersys(jj)%el(mod(toop,3)+1)
            k3=tersys(jj)%el(mod(toop+1,3)+1)
            call one_exception(k1,k2,k3,k1,0)
         endif
      enddo
   endif
   if(ip.gt.6) write(lut,'(a)')trim(line)
   deallocate(cn,an,grp)
   return
 contains
!
   subroutine one_exception(i1,i2,i3,itoop,ian)
! X:A,B when X is the Toop cation, A,B,C when symmetric, /anion if only for one
   integer i1,i2,i3,itoop,ian
   character token*80
   if(first) call put('EXCEPTIONS')
   first=.FALSE.
   if(itoop.gt.0) then
      token=trim(cn(i1))//':'//trim(cn(i2))//','//trim(cn(i3))
   else
      token=trim(cn(i1))//','//trim(cn(i2))//','//trim(cn(i3))
   endif
   if(ian.gt.0) token=trim(token)//'/'//trim(an(ian))
   call put(token)
   end subroutine one_exception
!
   subroutine put(token)
! add a token to the output line, start a new line if it does not fit
   character token*(*)
   integer nt
   nt=len_trim(token)
   if(ip+nt.gt.len(line)) then
      write(lut,'(a)')trim(line)
      line=' '
      ip=6
   endif
   line(ip:)=token(1:nt)
   ip=ip+nt+1
   end subroutine put
!
 end subroutine mqmqa_write_groups

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine skip_2_name
!\begin{verbatim}
 subroutine skip_2_name(line,ip,name,mode,ch1)
! extract name after skipping spaces
   implicit none
   character line*(*),name*(*),ch1*1
   integer ip,mode
!   logical eolch
!\end{verbatim}
! skip to finst nonspace 
   if(eolch(line,ip)) then
      name=' '
   else
      call getname(line,ip,name,mode,ch1)
   endif
    return
 end subroutine skip_2_name

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine correlate_const_and_quads
!\begin{verbatim}
! subroutine correlate_const_and_quads(loksp)
 subroutine correlate_const_and_quads(lokph)
! this subroutine should for each mqmqa constituent create their data
! called from gtp3B.F90.  NOT NEEDED FOR CALCULATIONS
! lokph is index of mqmqa phase record
! quad index element order for handling asymmetric variables in compvar
! el1  1 1 1 .. 1   ! 2   2  .. 2    ! 3 .. ! n-1
! el2  1 2 3 .. n-1 ! 2   3  .. n-1  ! 3 .. ! n-1
! quad 1 2 3    n   ! n+1 n+2   2n-1 ! 2n   ! (n-1)n/2
! With n elements and  one anion there are n-1 cations
! The anion element index can be any value from 1 to n
!
! i=el2ancat(j) is cation index of element j, a negative value mean anion
! i=con2quad(j) is index in quad fraction array of constituent j
!    it is populated using ijklx(cat1,cat2,1,1) where the 1 is the anion
! OC saves fractions in phase_varres%yfr(1..n) for a single sublattice
! there is no need to transfer fractions from quad to phase_varres%yfr
! A quad has 1 or 2 cations ALWAYS indexed from 1 .. n-1 (no anion fraction)
! i=el2ancat(j) is the cation index element j. If j is anion a negative value
! i=quadofel(j) is the cation index of an element i
! The anion element index is not used 
!  ... but its elllink is saved in xanione and element index in xanionalpha
!   
   implicit none
   integer lokph,loksp,nfr,isp,iel,jp,el1,el2
!\end{verbatim}
   integer cat1,cat2
   integer iv1
   integer, allocatable, dimension(:) :: inverse
   integer, allocatable, dimension(:) :: findan
   character quadname*24
   integer, allocatable, dimension(:) :: catindex
   integer noofcations
!
! called from create_asymmetry in gtp3B
   nfr=phlista(lokph)%nooffr(1)
!   write(*,7)lokph,nfr,noofel
!
   allocate(findan(noofel))
!   lokcs=phlista(lokph)%linktocs(1) composition set?
! note element numbers are not in order, the anion may be anywhere
!
! first step, find the anion, it is present in all constituents
! Stupid to do this here, it has already been found but lost
   findan=0
   do isp=1,nfr
      loksp=phlista(lokph)%constitlist(isp)
      iel=size(splista(loksp)%ellinks)
      do jp=1,iel
         el1=splista(loksp)%ellinks(jp)
         findan(el1)=findan(el1)+1
      enddo
   enddo
!   write(*,4)'3XQ elements: ',findan
! count the number of times an element occurs
!   write(*,22)(jp,elements(jp),ellista(jp)%alphaindex,ellista(jp)%symbol,&
!        jp=1,noofel)
! 2026-05-10 redesign: identify the anion via the first AA/XX quad's
! contyp(14,k) (which after the gtp3B reorder pass holds the anion species'
! splista index).  This is robust when several elements tie on findan
! (e.g. U-Cl with multiple U valencies has findan(U)==findan(CL)).
   el1=0; el2=0
   do isp=1,nfr
      if(mqmqa_data%contyp(5,isp).gt.0) then
         iv1=mqmqa_data%contyp(14,isp)
         if(iv1.ge.1 .and. iv1.le.noofsp) then
            el2=splista(iv1)%ellinks(1)
            exit
         endif
      endif
   enddo
   if(el2.le.0) then
! fallback to the count-based detection if no AA/XX found
      do jp=1,noofel
         if(findan(jp).gt.el1) then
            el1=findan(jp); el2=jp;
         endif
      enddo
   endif
! Maybe there are elements not dissolved in MQMQA as He or Ar?
!   write(*,*)'3XQ anion species index: ',mqmqa_data%anionspix
!
!   write(*,*)'3XQ multivalent? ',noofel,(noofel-1)*(noofel-2),mqmqa_data%nconst
   mqmqa_data%xanione=el2
   mqmqa_data%xanionalpha=ellista(el2)%alphaindex
!   write(*,6)ellista(mqmqa_data%xanione)%symbol,&
!        mqmqa_data%xanione,mqmqa_data%xanionalpha
!
! 2026-05-10 redesign: cation indexing now by species, not element.
! Build cat2species (cation_idx -> splista_idx), cat2el (cation_idx -> element
! alpha-idx), sp2cat (splista_idx -> cation_idx, neg if anion species),
! el2ancat (element alpha-idx -> first cation_idx for that element, neg if
! anion element, 0 if neither).  All paths populate the same arrays so
! downstream code (entropy, ternary asymmetry, list_quads) does not have to
! know whether the system has multivalent elements.
!
! The cation alphabetical order (1..ncat) is the order encoded in contyp(5,isp)
! for AA/XX quads and in contyp(6,isp), contyp(7,isp) for cross quads.  After
! the gtp3B alphabetical reorder pass, the splista index of the cation lives
! in contyp(13,isp) for AA/XX and contyp(11,isp), contyp(12,isp) for cross.
!
! Step 1: walk constituents and pick the splista index of each cation from
! its AA/XX (pure) quad.  Every cation in MQMQA must have a pure quad so
! this is sufficient.  For AA/XX, contyp(5,isp) is the cation alpha-index
! (1..ncat) and contyp(13,isp) is the cation splista index.  Cross quads
! are skipped here because gtp3B's "replace" pass has overwritten
! contyp(11,12) with sublattice indices, not splista indices.
   allocate(catindex(2*nfr))
   catindex=0
   if(mqmqa_data%nan.ge.2) then
! Claude 2026.11.06: several anions, the pair index contyp(5) is no longer
! the cation index.  Use the sublattice indices of the pair, contyp(11) for
! the cation and -contyp(12) for the anion, the same as in the entropy.
      if(allocated(mqmqa_data%pair2cat)) deallocate(mqmqa_data%pair2cat)
      if(allocated(mqmqa_data%pair2an)) deallocate(mqmqa_data%pair2an)
      if(allocated(mqmqa_data%an2species)) deallocate(mqmqa_data%an2species)
      allocate(mqmqa_data%pair2cat(mqmqa_data%npair))
      allocate(mqmqa_data%pair2an(mqmqa_data%npair))
      allocate(mqmqa_data%an2species(mqmqa_data%nan))
      mqmqa_data%pair2cat=0; mqmqa_data%pair2an=0; mqmqa_data%an2species=0
      do isp=1,nfr
         jp=mqmqa_data%contyp(5,isp)
         if(jp.gt.0) then
            iv1=mqmqa_data%contyp(11,isp)
            iel=-mqmqa_data%contyp(12,isp)
            mqmqa_data%pair2cat(jp)=iv1
            mqmqa_data%pair2an(jp)=iel
            if(iv1.ge.1 .and. iv1.le.size(catindex)) &
                 catindex(iv1)=mqmqa_data%contyp(13,isp)
            if(iel.ge.1 .and. iel.le.mqmqa_data%nan) &
                 mqmqa_data%an2species(iel)=mqmqa_data%contyp(14,isp)
         endif
      enddo
   else
   do isp=1,nfr
      if(mqmqa_data%contyp(5,isp).gt.0) then
         iv1=mqmqa_data%contyp(5,isp)
         if(iv1.ge.1 .and. iv1.le.size(catindex)) &
              catindex(iv1)=mqmqa_data%contyp(13,isp)
      endif
   enddo
   endif
! Step 2: count contiguous cations.
   noofcations=0
   do iv1=1,size(catindex)
      if(catindex(iv1).gt.0) noofcations=iv1
   enddo
   if(noofcations.le.0) then
      write(*,*)'3XQ ERROR: no cations found from contyp'
      gx%bmperr=4399
      goto 1000
   endif
! Step 3: allocate and fill cat2species, cat2el.
   if(allocated(mqmqa_data%cat2species)) deallocate(mqmqa_data%cat2species)
   if(allocated(mqmqa_data%cat2el)) deallocate(mqmqa_data%cat2el)
   allocate(mqmqa_data%cat2species(noofcations))
   allocate(mqmqa_data%cat2el(noofcations))
   do iv1=1,noofcations
      mqmqa_data%cat2species(iv1)=catindex(iv1)
! cation species has a single non-anion element
   mqmqa_data%cat2el(iv1)=ellista(splista(catindex(iv1))%ellinks(1))%alphaindex
   enddo
   deallocate(catindex)
! Step 4: el2ancat sized noofel (element alpha-idx -> first cat or anion mark).
   if(allocated(mqmqa_data%el2ancat)) deallocate(mqmqa_data%el2ancat)
   allocate(mqmqa_data%el2ancat(noofel))
   mqmqa_data%el2ancat=0
   do jp=1,noofel
      if(jp.eq.mqmqa_data%xanionalpha) then
         mqmqa_data%el2ancat(jp)=-jp
      else
         do iv1=1,noofcations
            if(mqmqa_data%cat2el(iv1).eq.jp) then
               mqmqa_data%el2ancat(jp)=iv1
               exit
            endif
         enddo
      endif
   enddo
! Step 5: sp2cat sized noofsp (species-> cation idx, -1 for anion species).
   if(allocated(mqmqa_data%sp2cat)) deallocate(mqmqa_data%sp2cat)
   allocate(mqmqa_data%sp2cat(noofsp))
   mqmqa_data%sp2cat=0
   do iv1=1,noofcations
      if(mqmqa_data%cat2species(iv1).ge.1 .and. &
           mqmqa_data%cat2species(iv1).le.noofsp) then
         mqmqa_data%sp2cat(mqmqa_data%cat2species(iv1))=iv1
!         write(*,604)iv1,mqmqa_data%cat2species(iv1)
      endif
   enddo
   if(mqmqa_data%anionspix.ge.1 .and. mqmqa_data%anionspix.le.noofsp) then
      mqmqa_data%sp2cat(mqmqa_data%anionspix)=-1
   endif
   if(mqmqa_data%nan.ge.2) then
! Claude 2026.11.06: mark all anion species (-anion index) and elements
      do iv1=1,mqmqa_data%nan
         isp=mqmqa_data%an2species(iv1)
         if(isp.ge.1 .and. isp.le.noofsp) then
            mqmqa_data%sp2cat(isp)=-iv1
            jp=ellista(splista(isp)%ellinks(1))%alphaindex
            mqmqa_data%el2ancat(jp)=-jp
         endif
      enddo
   endif
!
   if(mqmqtdb) then
      write(*,604)noofcations,(mqmqa_data%cat2species(iv1),iv1=1,noofcations)
604   format('3XQ cat2species: ',i3,5x,20(i3,1x))
      write(*,605)noofcations,(mqmqa_data%cat2el(iv1),iv1=1,noofcations)
605   format('3XQ cat2el     : ',i3,5x,20(i3,1x))
      write(*,606)noofel,(mqmqa_data%el2ancat(jp),jp=1,noofel)
606   format('3XQ el2ancat   : ',i3,5x,20(i3,1x))
!
      write(*,16)'3XQ Elements alphabetically:  ',&
           ((ellista(elements(jp))%symbol),jp=1,noofel)
16    format(a,20(1x,a2))
   endif
!
! Step 6: build con2quad using cation indices already in contyp(5..7).
! contyp(5,isp) > 0 means AA/XX (single cation, doubled); contyp(5)=0 means
! cross quad with cation alphas in (6,7).  This logic is independent of how
! many distinct cations any one element has, so it is correct for both
! mono- and multi-valent systems.
   if(allocated(mqmqa_data%con2quad)) deallocate(mqmqa_data%con2quad)
   allocate(mqmqa_data%con2quad(nfr))
   con2quadvalency: do isp=1,nfr
      if(mqmqa_data%nan.ge.2) then
! Claude 2026.11.06: several anions, cations and anions from the pairs
         call mqmqa_quad_cat_an(isp,cat1,cat2,el1,el2)
         mqmqa_data%con2quad(isp)=ijklx(cat1,cat2,el1,el2)
         cycle con2quadvalency
      endif
      try1: if(mqmqa_data%contyp(5,isp).gt.0) then
         cat1=mqmqa_data%contyp(5,isp)
         cat2=cat1
      else
         cat1=mqmqa_data%contyp(6,isp)
         cat2=mqmqa_data%contyp(7,isp)
      endif try1
      mqmqa_data%con2quad(isp)=ijklx(cat1,cat2,1,1)
      if(gx%bmperr.ne.0) then
         write(*,47)cat1,cat2
47       format('3XQ element index wrong',2i3)
         write(*,*)'3XQ ijklx index error',cat1,cat2
      endif
   enddo con2quadvalency
!   write(*,711)mqmqa_data%con2quad
!
! common code with or without valencies
!
! allocate also array with all A/X quads
   allocate(mqmqa_data%emquad(mqmqa_data%ncat))
! enter data in emquad
   cat1=1
   cat2=mqmqa_data%ncat
   do isp=1,mqmqa_data%ncat
      mqmqa_data%emquad(isp)=cat1; cat1=cat1+cat2; cat2=cat2-1
   enddo
! list quads (why?)
!   write(*,68)(mm,mm=1,mqmqa_data%nquad)
!   write(*,57)'3XQ emquads: ',(mqmqa_data%emquad(isp),isp=1,mqmqa_data%ncat)
!
! loop for all constituents of the mqmqa phase
! we should populate all structures of the %alphaindex of the element
! skipping the alphaindex of the anion
!   write(*,60)'3XQ constituents   :',(jp,jp=1,nfr),&
!              'mqmqa_data%con2quad:',(mqmqa_data%con2quad(jp),jp=1,nfr)
! icon is index of constituent in phase 1..n
! splista(icon)%symbol is species symbol
!   write(*,65)
!   write(*,70)(trim(splista(phlista(lokph)%constitlist(jp))%symbol),jp=1,nfr)
!
!   write(*,*)'3XQ Constituents in quad order:'
!   write(*,70)(trim(splista(phlista(lokph)%&
!        constitlist(mqmqa_data%con2quad(jp)))%symbol),jp=1,nfr)
!
!70 format('3XQ: ',10(a,', '))
!71 format('3XQ: ',2i3,3x,a)
!
   allocate(inverse(nfr))
!   write(*,87)
  do jp=1,nfr
      qqq: do el1=1,nfr
         cat1=mqmqa_data%con2quad(el1)
         if(cat1.eq.jp) then
            quadname=splista(phlista(lokph)%constitlist(el1))%symbol
            inverse(jp)=el1
            exit qqq
         endif
      enddo qqq
!      write(*,88)jp,trim(splista(phlista(lokph)%constitlist(jp))%symbol),&
!           el1,trim(quadname)
   enddo
!
! this is if we need to convert from xquad array to yfr
!   write(*,89)(inverse(jp),jp=1,nfr)
1000 continue
!   write(*,*)'3XQ leaving correlate_const_and_quads',lokph
   return
 end subroutine correlate_const_and_quads

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine list_quads(kk)
!\begin{verbatim}
 subroutine list_quads(kk)
! emergency subroutine because phlista protected in pmon6
! 2026-05-10 redesign: now multivalence-aware; iterates cat2species so an
! element with several cation species (e.g. U+ and U2 dimer) lists each.
   implicit none
   integer kk
!\end{verbatim}
   integer nel,iv1,isp
   integer, allocatable, dimension(:) :: quadix
!
   kk=0
   write(*,2)(ellista(elements(nel))%symbol,nel=1,noofel)   
2  format(/'3XQ In list_quads: Element names:      ',20(a2,1x))
! anion alpha-index has el2ancat < 0
   do nel=1,noofel
      if(mqmqa_data%el2ancat(nel).lt.0) kk=nel
   enddo
   if(kk.eq.0) then
      write(*,*)'You have a strange MQMQA system without any anion'
      goto 1000
   else
      write(*,4)ellista(elements(kk))%symbol,mqmqa_data%xanionalpha,&
           mqmqa_data%xanione
4     format('The anion element name, index and link: ',a,2i3)
   endif
! extract species index of quad
! mqmqa_data%cat2species set in correlate_const_and_quads which is maybe used
! elsewhere (config etropy?) and I do not dare change.  Just set a correct index
! Maybe this should be moved to gtp3B when reading database??
   allocate(quadix(size(mqmqa_data%cat2species)))
!
   do iv1=1,size(mqmqa_data%cat2species)
! very very clumsy but I forgotten the whole data structure ...
      call find_species_by_name_exact(&
           splista(mqmqa_data%cat2species(iv1))%symbol,isp)
      quadix(iv1)=isp
!      write(*,333)iv1,trim(splista(mqmqa_data%cat2species(iv1))%symbol),isp,&
!           mqmqa_data%cat2species(iv1)
! I do not understand ... mqmqa_data%cat2species has wrong index ???
333   format('3XQ cation:',i2,', name: "',a,'" species index: ',2i5)
   enddo
! cat elx spx  usimg mqmqa_data%cat2species(iv1)
! LA  2    3    3
! MG  3   11    5
! U   4   20    2??
! U2  -   22   18
! U3Q -   25   19
!
   write(*,3)size(mqmqa_data%el2ancat),mqmqa_data%el2ancat
3  format('3XQ el2ancat (element-alpha -> first cation idx):',i3,2x,20i3)
   if(allocated(mqmqa_data%cat2species)) then
      write(*,5)size(mqmqa_data%cat2species), &
           (splista(mqmqa_data%cat2species(iv1))%symbol, &
!           mqmqa_data%cat2el(iv1), quadix(iv1), &
           mqmqa_data%cat2el(iv1), quadix(iv1), &
           iv1=1,size(mqmqa_data%cat2species))
!            mqmqa_data%cat2species(iv1), &
!            mqmqa_data%cat2el(iv1), iv1=1,size(mqmqa_data%cat2species))
5     format('3XQ cation species cat -> symbol(element-alpha/species)',i3,':'/&
           20(a4,'(',i3,'/',i3,') '))
   endif
! one line per cation
   if(allocated(mqmqa_data%cat2species)) then
      write(*,10)
10    format(/'Cati Name',11x,'Species index')
      do iv1=1,size(mqmqa_data%cat2species)
! ONLY ENDMEMBER CATIONS, NO MIXED CATIONS LISTED HERE
! is cat2species really correct for multivalent cations as U
         write(*,20)iv1,splista(mqmqa_data%cat2species(iv1))%symbol,&
              quadix(iv1)
20       format(i3,2x,a,2x,i2)
!              mqmqa_data%cat2species(iv1)
!20       format(i3,2x,a,2x,a)
      enddo
   endif
!
1000 continue
   return
 end subroutine list_quads

 !/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine list_quads_with_single_cation
!\begin{verbatim}
 subroutine list_quads_with_single_cation(phres)
! emergency subroutine because phlista protected in pmon6
! 2026-05-10 redesign: now multivalence-aware; iterates cat2species so an
! element with several cation species (e.g. U+ and U2 dimer) lists each.
   implicit none
   type(gtp_phase_varres), pointer :: phres
!\end{verbatim}
   type(gtp_mqmqa_var), pointer :: mqf   
!   type(gtp_allinone), pointer :: box
   integer iv1,emq,kk,i0

   mqf=>phres%mqmqaf
   i0=ichar('0')
!
   write(*,10)
10 format('List of all cations also as species'/&
        'Cati Quad "no -Qij"    Quad index  Quad sequential  Species index')
   emq=0
   kk=1
! I may have to resort to list the phase constituents ...........
   loop1: do iv1=1,size(mqmqa_data%names_y_ik)
      write(*,20)iv1,mqmqa_data%names_y_ik(iv1),&
           'w_'//char(i0+iv1)//char(i0+iv1),&
           mqmqa_data%spqx_y_ik(iv1),mqmqa_data%spix_y_ik(iv1)
20    format(i3,2x,a,a,2i16)
   enddo loop1
   return
 end subroutine list_quads_with_single_cation

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine listconst
!\begin{verbatim}
 subroutine listconst(iph)
! emergency subroutine because phlista protected in pmon6
! 2026-05-10 redesign: cation indices for each quad come from contyp(5..7)
! (already encoded as 1..ncat after the alphabetical reorder pass), not via
! ellinks->el2ancat which collapses two cations sharing one element.
   implicit none
   integer iph
!\end{verbatim}
   integer lokph,lokcs,isp,iel,elx(4),elxx(4),jp,j4,nel,cations(2),jj,kk
! 2026-05-10: size elsym to at least 4 so the noofel<=3 print loop (which
! always indexes elsym(1..3)) doesn't go out of bounds when noofel<3.
   character :: elsym(max(4,noofel))*2

   elsym=' '
   kk=0
   do nel=1,noofel
      elsym(nel)=ellista(elements(nel))%symbol
      if(mqmqa_data%el2ancat(nel).lt.0) kk=nel
   enddo
   write(*,2)(elsym(jj),jj=1,noofel)
2  format(/'Element names:      ',20(a2,1x))
   write(*,3)size(mqmqa_data%el2ancat),mqmqa_data%el2ancat
3  format('3XQ el2ancat: ',i3,2x,20i3)
   if(kk.eq.0) then
      write(*,*)'You have a strange MQMQA system without any anion'
   endif
   write(*,4)elsym(kk),mqmqa_data%xanionalpha,&
        mqmqa_data%xanione
4     format('3XQ The anion element name, index and link: ',a,2i3)
!
   lokph=phases(iph)
   lokcs=phlista(lokph)%linktocs(1)
   isp=0
   write(kou,5)
5  format(/'Con  Quad Nel Elements      Elem index',2x,'Species name',&
        15x,'Cations')
   specie: do jp=1,phlista(lokph)%nooffr(1)
      isp=isp+1
      j4=phlista(lokph)%constitlist(jp)
      nel=size(splista(j4)%ellinks)
      elsym='  '
      elxx=1000
      element: do iel=1,nel
         elx(iel)=splista(j4)%ellinks(iel)
         elsym(iel)=ellista(elx(iel))%symbol
         elxx(iel)=ellista(splista(j4)%ellinks(iel))%alphaindex
      enddo element
! Cation indices in cation-alpha space (1..ncat) come straight from contyp:
!   col 5 > 0: AA/XX, both cation slots are this index
!   col 5 = 0: cross, the two cation alphas are in cols 6 and 7
      cations=0
      if(mqmqa_data%contyp(5,isp).gt.0) then
         cations(1)=mqmqa_data%contyp(5,isp)
         cations(2)=cations(1)
      else
         cations(1)=mqmqa_data%contyp(6,isp)
         cations(2)=mqmqa_data%contyp(7,isp)
      endif
      if(noofel.le.3) then
         write(kou,19)isp,mqmqa_data%con2quad(isp),nel,(elsym(kk),kk=1,3),&
              elxx,splista(j4)%symbol,cations
19       format(i3,i4,2x,i4,1x,3(a,2x),4(1x,i2),2x,a,2x,2i3)
      else
         write(kou,20)isp,mqmqa_data%con2quad(isp),nel,(elsym(kk),kk=1,4),&
              elxx,splista(j4)%symbol,cations
20       format(i3,i4,2x,i4,1x,4(a,2x),4(1x,i2),2x,a,2x,2i3)
      endif
   enddo specie
   write(*,*)'The quads are in the alphabetical order of the quad elements'
   return
 end subroutine listconst

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine listpartree
!\begin{verbatim}
 subroutine listpartree(lokph)
! list all endmembers and excess parameter records for a phase
! in order to understand the MQMQX phase
   implicit none
   integer lokph
!\end{verbatim}
   !\end{verbatim}
   type (gtp_endmember), pointer :: endmemrec
   type (gtp_interaction), pointer :: intrec
   type (gtp_property), pointer :: proprec
   integer intlevel,nofr,fracs(10),npr,intsave,ii,powers(3)
!   double precision vals(6)
   character*3 tab1
   character*6 tab2
   character*9 tab3
!
   type stack
      type(gtp_interaction), pointer :: current
   end type stack
   type(stack), dimension(:), allocatable :: intstack
!   
   intlevel=0; fracs=0
   tab1='---'
   tab2='------'
   tab3='---------'
   allocate(intstack(5))
   write(*,5)
5  format('3XQ list of the excess parameter tree')
!   
   endmemrec=>phlista(lokph)%ordered
!   if(associated(endmemrec)) write(*,*)'3XQ there is an endmember'
   emloop: do while(associated(endmemrec))
      nofr=1
      fracs(nofr)=endmemrec%fraclinks(1,1)
      intrec=>endmemrec%intpointer
!
      if(associated(intrec)) write(*,10)fracs(1)
10    format('3XQ interactions from endmember ',i3)
      intsave=0
      nofr=nofr+1
      intloop:do while(associated(intrec))
         fracs(nofr)=intrec%fraclink(1)
         proprec=>intrec%propointer
         if(.not.associated(proprec)) then
            write(*,20)intsave+1,fracs(nofr)
20          format('3XQ interaction record level',i3,', constituent',i3)
         else
            proploop: do while(associated(proprec))
               if(.not.associated(proprec%asymdata)) then
                  powers=0
               else
                  powers(1)=proprec%asymdata%ppow
                  powers(2)=proprec%asymdata%qpow
                  powers(3)=proprec%asymdata%rpow
               endif
               npr=proprec%antalprop
               if(intsave.eq.0) then
                  write(*,100)' ',intsave+1,npr,powers,(fracs(ii),ii=1,nofr)
               elseif(intsave.eq.1) then
                  write(*,100)tab1,intsave+1,npr,powers,(fracs(ii),ii=1,nofr)
               elseif(intsave.eq.2) then
                  write(*,100)tab2,intsave+1,npr,powers,(fracs(ii),ii=1,nofr)
               elseif(intsave.eq.3) then
                  write(*,100)tab3,intsave+1,npr,powers,(fracs(ii),ii=1,nofr)
               else
                  write(*,100)'---',intsave+1,npr,powers,(fracs(ii),ii=1,nofr)
               endif
100            format('3XQ ',a,' at level ',i1,', func: ',i2,&
                    ', powers: ',3i2,', constituents ',9i3)
               proprec=>proprec%nextpr
            enddo proploop
         endif
         if(associated(intrec%highlink)) then
! save intrec%nextlink and jump to higher level
            intsave=intsave+1
            intstack(intsave)%current=>intrec%nextlink
            intrec=>intrec%highlink
            nofr=nofr+1
            fracs(nofr)=intrec%fraclink(1)
         else
! check the nextlink, pop saved if empty
            intrec=>intrec%nextlink
            pop: do while(.not.associated(intrec))
               write(*,*)'3XQ pop stack'
               if(intsave.gt.0) then
                  intrec=>intstack(intsave)%current
                  intsave=intsave-1
                  nofr=nofr-1
               else
                  exit intloop
               endif
            enddo pop
            cycle intloop
         endif
! if we come here there are no more interaction records for this endmember
      enddo intloop
!
!      write(*,*)'3XQ next endmember'
      endmemrec=>endmemrec%nextem
!
   enddo emloop
   write(*,*)'No more parameters'
      return
 end subroutine listpartree

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!addtotable subroutine quadprops
! subroutine quadprops(lokcs,spix)
!\begin{verbatim}
 subroutine quadprops
! subroutine to list mqmqa_data%contyp used in pmon6
!   integer lokcs
!\end{verbatim}
!   type(gtp_allinone), pointer :: box
!   character*300 line1,line2,qline
!   character*2, dimension(:), allocatable :: quadcat
   integer i1,i2
! lokph ?
! splista(phlista(lokph)%constitlist(nk))%symbol
! unfinished here
   write(*,*)'3XQ quadprops unfinished'
!   phvar=>ceq%phase_varres(lokcs)
   do i2=1,mqmqa_data%nconst
!      loksp=phlista(lokph)%constitlist(i2)
!      loksp2=mqmqa_data%con2quad(i2)
!      loksp3=mqmqa_data%emquad(i2)
!      loksp4=mqmqa_data%quad2compvar(i2)
!
      write(kou,3433)i2,(mqmqa_data%contyp(i1,i2),i1=1,14),&
           trim(mqmqa_data%quadlist(i2))
! to be added mqmqa_data%constoi(i1,i2),i1=1,4 with format 4F5.1
!             phvar%yfr(i2)                    with format F5.2
!      loksp,loksp2,loksp3,loksp4,
3433  format('Quad ',i3,': ',4i3,1x,i4,1x,4i3,1x,i3,1x,4i3,1x,a)
!                            4      1     4      1     4        spix
   enddo
   write(*,*)mqmqa_data%emquad
   return
 end subroutine quadprops

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!addtotable subroutine list_ternary_cations
!\begin{verbatim}
 subroutine list_ternary_cations(asymter,phres)
! subroutine list_ternary_cations(asymter,new_toop,phres)
! subroutine to list \varkappa, \xi and y_ik definitions
   implicit none
   integer asymter
!   integer asymter,new_toop
   type(gtp_phase_varres), pointer :: phres
!\end{verbatim}
   integer i1
   type(gtp_mqmqa_var), pointer :: mqf
!
   mqf=>phres%mqmqaf
!   write(*,*)'3XQ line 6934 asymter: ',asymter
!   write(*,10)(trim(mqf%names_y_ik(i1)),i1=1,size(mqf%names_y_ik))
   if(asymter.eq.0) then
      write(*,11)
11    format(/'3XQ Ternary Quadruplets',36x,'Quadruplet indices')
      do i1=1,size(tersys)
         write(*,20)i1,trim(mqmqa_data%names_y_ik(tersys(i1)%el(1))),&
              trim(mqmqa_data%names_y_ik(tersys(i1)%el(2))),&
              trim(mqmqa_data%names_y_ik(tersys(i1)%el(3))),&
              mqmqa_data%spqx_y_ik(tersys(i1)%el(1)),&
              mqmqa_data%spqx_y_ik(tersys(i1)%el(2)),&
              mqmqa_data%spqx_y_ik(tersys(i1)%el(3))
!              mqmqa_data%el2quad(tersys(i1)%el(1)),&
!              mqmqa_data%el2quad(tersys(i1)%el(2)),&
!              mqmqa_data%el2quad(tersys(i1)%el(3))
20       format(i7,',   1:',a,'   2: ',a,'   3: ',a,20x,3i3)
      enddo
   else
! list just one ternary with new asymmetry
      i1=asymter
         write(*,20)i1,trim(mqmqa_data%names_y_ik(tersys(i1)%el(1))),&
              trim(mqmqa_data%names_y_ik(tersys(i1)%el(2))),&
              trim(mqmqa_data%names_y_ik(tersys(i1)%el(3)))
   endif
   return
 end subroutine list_ternary_cations

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine list_my_opinion_of_mqmqa
!\begin{verbatim}
 subroutine list_my_opinion_of_mqmqa
! subroutine to list this
   implicit none
!\end{verbatim}
!23456789.123456789.123456789.123456789.123456789.123456789.123456789.123456789.
!        '23456789.123456789.123456789.123456789.123456789.123456789.123456789.
! 72-80  '123456789.------    
   write(kou,100)
100 format(/'3XQ Listing the composition variables in the MQMQA model and ',&
         'their relations.'/&
         'The MQMQA model for salts has 2 sublattices but describes its ',&
         'composition using ',/&
       'a single set of sites with quadruplet fractions with a single anion.',/&
         'The quadruplets are denoted w_ij here and their sum is unity and ',&
         'they provide ',/&
         'the correct mass balance. The subscript _ij denotes two cations ',&
         'and the indexing',/&
         'is normally w_(i=1..n,j=i..n) for n cations, but x_ij and x_ji ',&
         'is the same.'/&
       'For the other constitution variables the order of the index matters!',/&
         'The variables vk_ij, xi_ij and y_i/k do not fulfil ',&
         'massbalance relations.',/&
         'vk stands for the greek varkappa letter and xi for the ksi letter.'//&
         'The reference state of the MQMQA phase has one endmember parameter ',&
         'for each',/&
         'quadruplet fraction x_ij because this implementation assumes a ',&
         'single anion.',/&
         'The y_i/k variables have a redundant anion index k and are related ',&
         'to the amount ',/&
         'of cation i but it is not the correct fraction of cation i.',//&
         'The xi_ij and y_i/k are the same unless j is a Toop element in ',&
         'the ternary',/&
         'i-j-m, in such cases y_m/k is added to xi_ij.'//&
         'The quasichemical configurational entropy has additional ',&
         'constituent variables ',/&
         'which are not used for the excess Gibbs energy.',//&
         'Is this enough? ')
!
   return
 end subroutine list_my_opinion_of_mqmqa

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!addtotable subroutine list_mqmqa_variables
!\begin{verbatim}
 subroutine list_mqmqa_variables(phres)
! subroutine to list \varkappa, \xi and y_ik definitions
   implicit none
   type(gtp_phase_varres), pointer :: phres
!\end{verbatim}
   integer nv,i,j,k,ip,i0,nv2,ix,jx,lenhead
   type(gtp_allinone), pointer :: box
   type(gtp_mqmqa_binary), pointer :: bfix
   character*300 line1,line2,qline,xijheader
   character*2, dimension(:), allocatable :: quadcat
   character*3 fact(0:2)
   character*10 vk_val
   type(gtp_mqmqa_var), pointer :: mqf   
!
   fact(0)='0.0'
   fact(1)='1.0'
   fact(2)='0.5'
   mqf=>phres%mqmqaf
!
   write(kou,4124)mqmqa_data%nquad,mqmqa_data%ncat
4124 format(/'3XQ Listing of quads and asymmetries using varkappadefs:'/&
        'The ',i3,' quads for ',i2,' cations are arranged ',&
        'in order of the n cations:'/&
        'Quad  ',9x,'1   2  ...  n | n+1 n+2 ... 2n-1 | 2n .. | n(n+1)/2'/&
        'Cation',9x,'1   1  ...  1 | 2   2   ...  2   | 3  .. | n'/&
        'Cation',9x,'1   2  ...  n | 2   3   ...  n   | 3  .. | n')
!
! identify the actual cations in all quads as above
! create the local quadcat indices array used for the vk_ij quad dependences 
   if(.not.allocated(quadcat)) then
      allocate(quadcat(mqmqa_data%nquad))
!      write(*,*)'3XQ size of quadcat: ',size(quadcat)
   endif
   line1='Cat1:'
   ip=6
   i0=ichar('0')
   k=1
! To fix problems here see around line 4100 about box%ivk_ij, %jvk_ji %kvk_ijk
   do i=1,mqmqa_data%ncat
      do j=i,mqmqa_data%ncat
         line1(ip:ip+2)='  '//char(i0+i)
         quadcat(k)(1:1)=char(i0+i)
         k=k+1
         ip=ip+3
      enddo
      line1(ip:ip)='| '
     ip=ip+2
   enddo
51 format(a)
   line2='Cat2:'
   qline='Quad:'
   ip=6
   k=1
   i0=ichar('0')
   do i=1,mqmqa_data%ncat
      do j=i,mqmqa_data%ncat
         line2(ip:ip+2)='  '//char(i0+j)
         quadcat(k)(2:2)=char(i0+j)
         if(k.lt.10) then
            qline(ip:ip+2)='  '//char(i0+k)
         else
            qline(ip:ip+2)=' 1'//char(i0+k-10)
         endif
         ip=ip+3
         k=k+1
      enddo
      line2(ip:ip)='| '
      qline(ip:ip)='| '
      ip=ip+2
   enddo
! nice output of quads and cation dependencies
   write(*,51)trim(qline)
   write(*,51)trim(line1)
   write(*,51)trim(line2)
!
! List the quades with a single cation
   call list_quads_with_single_cation(phres)
!
! This call initiates values in ivk_ij jvk_ji and denom used below
   write(*,*)'3XQ in list_mqmqa_variables call calcasymvar force reinitiate'
   call calcasymvar(phres,1)
   if(gx%bmperr.ne.0) goto 1000
!
   write(*,11)mqmqa_data%nquad
11 format(/'The ',i2,' w_ij fractions ordered: w_11, w_12, .. w_1n, ',&
        'w_22, .. w_2n, ... w_nn')
   write(*,12)(mqf%xquad(ip),ip=1,mqmqa_data%nquad)
12 format(6f10.6)
   write(*,13)
13 format('w_ij or w_ji is the same value which is not true for vk_ij etc..'/)
! quadcat(k)(1:2) are the 2 cation indices (as characters) in quad k
! ivk_ij, ivk_ji, kvk_ijk arrays of quad indices indices
!   vkloop: do nv=1,size(mqf%compvar)
!      box=>mqf%compvar(nv)
! box%ivk_ij(1..n) are indices of quads to be added 
!      write(*,100)'vk_ij',(box%ivk_ij(cat1),cat1=1,size(box%ivk_ij))
!      write(*,100)'vk_ji',(box%jvk_ji(cat1),cat1=1,size(box%jvk_ji))
!      write(*,100)'denom',(box%kvk_ijk(cat1),cat1=1,size(box%kvk_ijk))
!100   format(a,10i3)
!   enddo vkloop

! Problem that box%ivk_ij etc are not allocated ... we must call calcasymvar
!
! allocate(box%ivk_ij( ... done by the elegant [ ... ] statement
! allocate(box%jvk_ij( ... done by the elegant [ ... ] statement
!
   write(*,8778)
8778 format('3XQ All other constituent variables are functions of these ',&
          'quadruplets.',/&
          'IMPORTANT: w_ij=w_ji, the order of indices for w_ij is irrelevant.'/)

!   write(*,101)mqmqa_data%ncat*(mqmqa_data%ncat-1)/2,size(mqf%compvar)
   write(*,101)size(mqf%compvar)
101 format('3XQ The expressions for the',i3,' varkappa constituent variables.'/&
         'IMPORTANT: vk_ij is not equal to vk_ji.')
!
   vkloop2: do nv=1,size(mqf%compvar)
! _ij
      box=>mqf%compvar(nv)
      bfix=>mqbinary(nv)
      write(*,103)nv
103   format('Varkappa variable: ',i3,', summing quads: ')
      line1='w_'//quadcat(bfix%ivk_ij(1))
      ip=len_trim(line1)+1
      k=2
      do while(k.le.size(bfix%ivk_ij))
         line1(ip:)='+w_'//quadcat(bfix%ivk_ij(k))
         k=k+1
         ip=ip+5
      enddo
! To fix problems here see around line 4100 about box%ivk_ij, %jvk_ji %kvk_ijk
      write(vk_val,104)box%vk_ij
104   format(f10.6)
      write(*,105)'vk_'//char(i0+bfix%cat1)//char(i0+bfix%cat2)//&
           ' = '//vk_val//' ('//trim(line1)//')/denom'
! _ji
105   format(a)
      line2='w_'//quadcat(bfix%jvk_ji(1))
      ip=len_trim(line2)+1
      k=2
      do while(k.le.size(bfix%jvk_ji))
         line2(ip:)='+w_'//quadcat(bfix%jvk_ji(k))
         k=k+1
         ip=ip+5
      enddo
      write(vk_val,104)box%vk_ji
      write(*,105)'vk_'//char(i0+bfix%cat2)//char(i0+bfix%cat1)//&
           ' = '//vk_val//' ('//trim(line2)//')/denom'
! _denom
! NOTE some quad fractions may appear twice!! should be removed
      qline=trim(line1)//'+'//trim(line2)//' +x_'//quadcat(bfix%kvk_ijk(1))
      ip=len_trim(qline)+1
      k=2
      do while(k.le.size(bfix%kvk_ijk))
         qline(ip:)='+w_'//quadcat(bfix%kvk_ijk(k))
         k=k+1
         ip=ip+5
      enddo
      write(*,106)'denom: = '//trim(qline)
106   format(19x,a)
   enddo vkloop2
!
!=====================================================================
! Now list expression and value of for y_ik
! We have w_11, w_12, .... w_1n, w_22, w_23, ... w_2n, w_33, ... w_nn
!  y_i/k = 0.5 * w_ii + 0.5 * w_ij  
! y_1/k = w_11 + 0.5w_12 + 0.5*w_13 + ... + 0.5*w_15 + ... + 0*w_22 + ...
! y_5/k = 
!
! w_11, w_12, w_13 / w_12, w_22, w_23 / w_13, w_23, w_33;  NOTE w_ij=w_ji
!
   write(*,109)mqmqa_data%ncat
109 format(/'3XQ The',i3,' y_i/k constituent variables as functions of quads.',&
         /'Remember w_ij and w_ji represent the same quadruplet fraction!')
   xijheader='y_i/k:  value       '
   ip=18
   header1: do nv=1,mqmqa_data%ncat
      header2: do nv2=nv,mqmqa_data%ncat
         xijheader(ip:ip+4)='w_'//char(i0+nv)//char(i0+nv2)
         ip=ip+5
      enddo header2
   enddo header1
   lenhead=ip
!
! The y_ik does not change with asymmetries !!!!!!!!!!!!!!!!!
!
   write(*,110)xijheader(1:lenhead)
   ally_ik: do ix=1,mqmqa_data%ncat
      line1='y_'//char(i0+ix)//'/k:  '
      write(line1(7:16),'(F10.6)')mqf%y_ik(ix)
      ip=17
      coeffs1: do nv=1,mqmqa_data%nquad
         if(mqmqa_data%dy_ik(ix,nv).ne.0.0D0) then
            write(line1(ip:ip+4),808)mqmqa_data%dy_ik(ix,nv)
808         format(F4.1)
         else
            line1(ip:ip+4)='  - '
         endif
         ip=ip+5
      enddo coeffs1
      write(*,110)line1(1:ip)
110   format(a)
   enddo ally_ik
   write(*,810)
810 format('VERY IMPORTANT: The y_i/k variable is not the correct fraction ',&
         'of the element i'/&
         'in the phase because it ignores the stoichiometry'/&
         'of the quadruplet species.')
!
!=====================================================================
! Now list the xi_ij and their asymmetries
!   write(*,*)'3XQ ******************************************************'
!   write(*,*)'3XQ line 6309 size dxij_ij: ',size(mqf%compvar(1)%dxi_ij)
!   write(*,*)'3XQ ******************************************************'
!
   write(*,200)2*size(mqf%compvar)
200 format(/'3XQ line 6301 The ',i3,' xi_ij/k constituent variables.'/&
         'For symmetric systems xi_ij/k = y_i/k. ',&
         'But if "j" is a Toop element in',/&
         'the ternary i-j-\nu then y_\nu/k is added to xi_ij/k.'/&
         'REMEMBER xi_ij and xi_ji are NOT THE SAME !!!',/&
         'Below the xi_ij, xi_ji are expressed as sums of the symmetric ',&
         'w_ij fractions.')
!         'It is important to remember that xi_ij IS NOT EQUAL to xi_ji! ')
!
! Set xi_ij coefficients for a symmetric system xi_ij = y_i/k; xi_ji = y_j/k
! Cannot be made here as values are already set!! moved to line 3939
!
! Below is just listing
   xijheader(1:8)='xi_ij:  '
   write(*,110)xijheader(1:lenhead)
   ix=1
   jx=2
   xiloop: do nv=1,size(mqf%compvar)
      line1='xi_'//char(i0+ix)//char(i0+jx)//':'
      write(line1(7:16),'(F10.6)')mqf%compvar(nv)%xi_ij
      ip=17
! xij_ij should be the same as y_ik
      do nv2=1,mqmqa_data%nquad
         if(mqbinary(nv)%dxi_ij(nv2).eq.0.0D0) then
            line1(ip:ip+4)='   - '
         else
            write(line1(ip:ip+4),777)mqbinary(nv)%dxi_ij(nv2)
777         format(f5.1)
         endif
         ip=ip+5
      enddo
      write(*,110)line1(1:ip)
      line1='xi_'//char(i0+jx)//char(i0+ix)//':'
      write(line1(7:16),'(F10.6)')mqf%compvar(nv)%xi_ji
      ip=17
! xi_ij should be the same as y_jk   ??
      do nv2=1,mqmqa_data%nquad
         if(mqbinary(nv)%dxi_ji(nv2).eq.0.0d0) then
            line1(ip:ip+4)='   - '
         else
            write(line1(ip:ip+4),777)mqbinary(nv)%dxi_ji(nv2)
         endif
         ip=ip+5
      enddo
      write(*,110)line1(1:ip)
      jx=jx+1
      if(jx.gt.mqmqa_data%ncat) then
         ix=ix+1
         jx=ix+1
      endif
   enddo xiloop
!
!   write(*,333)
!333 format(/'3XQ The symmetries of the ternary systems')
   call list_tersys
!
1000 continue
!   write(*,1100)
   return
 end subroutine list_mqmqa_variables

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine list_tersys
!\begin{verbatim}
 subroutine list_tersys
! list expressions for vk, xi and y and current values for all compvar
   implicit none
!   type(gtp_phase_varres), pointer :: phres
!\end{verbatim}
!   type(gtp_mqmqa_var), pointer :: mqf
!   type(gtp_allinone), pointer :: box
   integer iz,j4
!
! Claude 2026.11.07: several anions have their own listing
   if(mqmqa_data%ncon2.ge.2) then
      call list_mqmqa_asym2(2)
      goto 1000
   endif
   ts: if(allocated(tersys)) then
! this popular listing is repeated twice in gtp3XQ.F90, 3 times in pmon6.F90
      write(*,3101)size(tersys)
3101  format(/'3XQ Listing of the',i3,' ternary systems and their asymmetries',&
  /'  i seq   cat1 cat2 cat3',4x,'emquads',5x,'T/0 T/0 T/0  asym',4x,'binaries')
      do iz=1,size(tersys)
         write(*,3201)iz,tersys(iz)%seq,(tersys(iz)%el(j4),j4=1,3),&
              tersys(iz)%emquad,tersys(iz)%isasym,tersys(iz)%asymm,&
              tersys(iz)%binsys
3201     format(i3,i4,1x,3(i5),3x,3(i3),3x,3i4,3x,a,2x,3i4)
      enddo
!
!3101 format(/'3XQ Listing of the',i3,' ternary systems and their asymmetries',&
!  /'  i  seq   cat1 cat2 cat3',6x,'emquads',6x,'T/0 T/0 T/0    asymmetry code')
!           /'  i tern   cat1 cat2 cat3       T/0 T/0 T/0    asymmetry code')
!      do iz=1,size(tersys)
!         write(*,3201)iz,tersys(iz)%seq,(tersys(iz)%el(j4),j4=1,3),&
!              tersys(iz)%emquad,tersys(iz)%isasym,tersys(iz)%asymm
!3201     format(i3,i5,2x,3(1x,i4),2x,3(1x,i3),3x,3i4,5x,a)
!
      write(*,3301)
3301  format('The cat1/2/3 columns are cations.  ',&
           'A 1 in T/0 columns indicate Toop cation')
   else
      write(kou,*)'No ternary asymmetry data allocated'
   endif ts
!
1000 continue
   return
 end subroutine list_tersys

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine list_compvar
!\begin{verbatim}
 subroutine list_compvar(phres)
! list expressions for vk, xi and y and current values for all compvar
   implicit none
   type(gtp_phase_varres), pointer :: phres
!\end{verbatim}
   type(gtp_mqmqa_var), pointer :: mqf
   type(gtp_allinone), pointer :: box   
   type(gtp_mqmqa_binary), pointer :: bfix
   character*300 line1,line2,qline
   character*10 vk_val
   character*2, dimension(:), allocatable :: quadcat
   integer nv,i0,ip,i,j,k,q1,q2
!
   write(*,*)'3XQ in list_compvar'
   mqf=>phres%mqmqaf
!
   allocate(quadcat(mqmqa_data%nquad))
   i0=ichar('0')
   k=1
! initiate quadcat to be 2 indices appropriate to quadindices
   iniquadcat: do i=1,mqmqa_data%ncat
      do j=i,mqmqa_data%ncat
         quadcat(k)=char(i0+i)//char(i0+j)
         k=k+1
      enddo
   enddo iniquadcat
   write(*,10)quadcat
10 format('3XQ w_ij   : ',20(a,' '))
   write(*,11)(i,i=1,size(quadcat))
11 format('3XQ indices: ',20(i2,1x))
!
!
   vkloop2: do nv=1,size(mqf%compvar)
! _ij
      box=>mqf%compvar(nv)
      bfix=>mqbinary(nv)
      write(*,103)nv,size(bfix%ivk_ij),size(bfix%jvk_ji),size(bfix%kvk_ijk)
103   format('Varkappa variable: ',i3,', sizes: ',3i3,', summing quads: ')
!      line1='x_'//quadcat(bfix%ivk_ij(1)) this should be quadruplets
      line1='w_'//quadcat(bfix%ivk_ij(1))
      ip=len_trim(line1)+1
      k=2
      do while(k.le.size(bfix%ivk_ij))
         line1(ip:)='+w_'//quadcat(bfix%ivk_ij(k))
         k=k+1
         ip=ip+5
      enddo
! To fix problems here see around line 4100 about box%ivk_ij, %jvk_ji %kvk_ijk
      write(vk_val,104)box%vk_ij
104   format(f10.6)
      write(*,105)'vk_'//char(i0+bfix%cat1)//char(i0+bfix%cat2)//&
           ' = '//vk_val//' ('//trim(line1)//')/denom'
! _ji
105   format(a)
      line2='w_'//quadcat(bfix%jvk_ji(1))
      ip=len_trim(line2)+1
      k=2
      do while(k.le.size(bfix%jvk_ji))
         line2(ip:)='+w_'//quadcat(bfix%jvk_ji(k))
         k=k+1
         ip=ip+5
      enddo
      write(vk_val,104)box%vk_ji
      write(*,105)'vk_'//char(i0+bfix%cat2)//char(i0+bfix%cat1)//&
           ' = '//vk_val//' ('//trim(line2)//')/denom'
! _denom
! NOTE some quad fractions may appear twice!! should be removed
      qline=trim(line1)//'+'//trim(line2)//' +w_'//quadcat(bfix%kvk_ijk(1))
      ip=len_trim(qline)+1
      k=2
      do while(k.le.size(bfix%kvk_ijk))
         qline(ip:)='+w_'//quadcat(bfix%kvk_ijk(k))
         k=k+1
         ip=ip+5
      enddo
      write(*,106)'denom: = '//trim(qline)
106   format(11x,a)
   enddo vkloop2
!------------------------------ indices
   write(*,200)
200 format('3XQ same information using quad indices')
   write(*,10)quadcat
!10 format('3XQ line 7339: ',20(a,' '))
   write(*,11)(i,i=1,size(quadcat))
!11 format('3XQ indices  : ',20(i2,1x))
!
! repeat using quad fraction indices
   vkloop3: do nv=1,size(mqf%compvar)
      box=>mqf%compvar(nv)
      bfix=>mqbinary(nv)
! ij
      line1=' '
      q2=1
      do q1=1,size(bfix%ivk_ij)
         write(line1(q2:q2+3),205)bfix%ivk_ij(q1)
205      format(' +',i2)
         q2=q2+4
      enddo
      write(*,105)'vk_'//char(i0+bfix%cat1)//char(i0+bfix%cat2)//&
           ' = ('//trim(line1)//')/denom'
! ji
      line2=' '
      q2=1
      do q1=1,size(bfix%jvk_ji)
         write(line2(q2:q2+3),205)bfix%jvk_ji(q1)
         q2=q2+4
      enddo
      write(*,105)'vk_'//char(i0+bfix%cat2)//char(i0+bfix%cat1)//&
           ' = ('//trim(line2)//')/denom'
! denom
      qline=trim(line1)//trim(line2)
      q2=len_trim(qline)+1
      do q1=1,size(bfix%kvk_ijk)
         write(qline(q2:q2+3),205)bfix%kvk_ijk(q1)
         q2=q2+4
      enddo
      write(*,105)'      denom = '//trim(qline)
   enddo vkloop3
!
   return
 end subroutine list_compvar

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable subroutine quad2cat
!\begin{verbatim}
 subroutine quad2cat(quad,nc,cats)
! convert a quad index to one or 2 cation indices
   implicit none
   integer quad,nc,cats(2)
!\end{verbatim}
   integer jj
!   type(gtp_phase_varres), pointer :: phres
! 1  2  3  4  5 | 6  7  8  9 | 10 11 12 | 13 14 | 15  xquad indices 
! 1               2             3          4       5  emquad(i) is xquad index
! 1  1  1  1  1 | 2  2  2  2 |  3  3  3 |  4  4 |  5  cat1
! 1  2  3  4  5 | 2  3  4  5 |  3  4  5 |  4  5 |  5  cat2
!
   cats(1)=0
   loop1: do jj=2,size(mqmqa_data%emquad)
! loop starts from 2nd index.  Using the example above with 5 cations:
! if quad is  4, it is less than emquad(2) which is 6;  cat1=1; cat2=1+4-1=4
! if quad is 11, it is less than emquad(4) which is 13; cat1=3; cat2=3+11-10=4
! if quad is 13, it is less than emquad(5) which is 15; cat1=4; cat2=3+13-13=4
! This routine seems wrong everytime I look at it ... but it evidently works 
      if(quad.lt.mqmqa_data%emquad(jj)) then
! the lowest cation index is jj-1
         nc=1; cats(1)=jj-1
         if(quad.eq.mqmqa_data%emquad(jj-1)) then
! a single cation
            cats(2)=cats(1)
         else
! the second cation is by adding the difference
            nc=2; cats(2)=cats(1)+quad-mqmqa_data%emquad(jj-1)
         endif
         exit loop1
      else
! the last quad always has the same cation twice
         nc=1; cats(1)=jj; cats(2)=jj 
      endif
   enddo loop1
   return
 end subroutine quad2cat

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

!\addtotable logical function mqmqa_exact_salt
!\begin{verbatim}
 logical function mqmqa_exact_salt(ceq)
! Claude 2026.10.15: TRUE if the overall composition from the mass balance
! conditions is exactly a charge neutral salt of the MQMQA phase.  Then the
! chemical potentials are undetermined and the calculation is meaningless.
! Only for systems with all elements in the MQMQA phase.  For elements with
! several valencies the salt composition is a range, the calculation is
! meaningless only at the ends, all cations with lowest or highest valency.
   implicit none
   TYPE(gtp_equilibrium_data), pointer :: ceq
!\end{verbatim}
   integer, parameter :: mspel=10
   double precision tpval(2),xknown(maxel),antot,rmin(maxel),rmax(maxel)
   double precision stoi(mspel),extra(5),smass,qsp,summin,summax,xan,rat
   integer lokph,jl,loksp,nspel,ielno(mspel),nextra,ie,ian,icat
   mqmqa_exact_salt=.false.
! Claude 2026.11.06: only implemented for a single anion
   if(mqmqa_data%nan.ge.2) goto 1000
   ian=mqmqa_data%xanionalpha
   if(ian.le.0) goto 1000
! rmin(ie), rmax(ie) smallest and largest number of anions per atom of
! cation element ie from quads with a single cation, negative if none
   rmin=-one; rmax=-one
   do lokph=1,noofph
      if(.not.btest(phlista(lokph)%status1,PHMQMQX)) cycle
      do jl=1,phlista(lokph)%tnooffr
         loksp=phlista(lokph)%constitlist(jl)
         call get_species_data(loksp,nspel,ielno,stoi,smass,qsp,nextra,extra)
         if(gx%bmperr.ne.0) then
            gx%bmperr=0; goto 1000
         endif
! only quads with one cation element and the anion
         if(nspel.ne.2) cycle
         if(ielno(1).eq.ian) then
            icat=ielno(2); rat=stoi(1)/stoi(2)
         elseif(ielno(2).eq.ian) then
            icat=ielno(1); rat=stoi(2)/stoi(1)
         else
            cycle
         endif
         if(rmin(icat).lt.zero) then
            rmin(icat)=rat; rmax(icat)=rat
         else
            rmin(icat)=min(rmin(icat),rat); rmax(icat)=max(rmax(icat),rat)
         endif
      enddo
   enddo
   tpval=zero
   call extract_massbalcond(tpval,xknown,antot,ceq)
   if(gx%bmperr.ne.0) then
      gx%bmperr=0; goto 1000
   endif
   xan=xknown(ian)
   if(xan.le.zero) goto 1000
   summin=zero; summax=zero
   do ie=1,noel()
      if(ie.eq.ian .or. xknown(ie).le.zero) cycle
! an element not in the MQMQA phase
      if(rmin(ie).lt.zero) goto 1000
      summin=summin+rmin(ie)*xknown(ie)
      summax=summax+rmax(ie)*xknown(ie)
   enddo
   if(abs(summin-xan).le.1.0D-5*xan .or. abs(summax-xan).le.1.0D-5*xan) &
        mqmqa_exact_salt=.true.
1000 continue
   return
 end function mqmqa_exact_salt

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!

! asymmetry code
! j is the Toop element in i-j-\nu
! i is the Toop element in i-j-\gamma
!
!                 \sum_a=(i,\nu) \sum_b=(i,\nu) w_ab/kk                ivk_ij
! vk_ij/kk = ------------------------------------------------------- = -------
!            \sum_a=(i,j,\nu,\gamma) \sum_b=(i,j,\nu,\gamma) w_ab/kk   denom_ij
!
!                 \sum_a=(j,\gamma) \sum_b=(j,\gamma) w_ab/kk          jvk_ji
! vk_ji/kk = ------------------------------------------------------- = ------
!            \sum_a=(i,j,\nu,\gamma) \sum_b=(i,j,\nu,\gamma) w_ab/kk   denom_ij
!
! NOTE w_ij = w_ji and occures only once in sums !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! ivk_ij = w_i,i + w_i,\nu + w_\nu,\nu
! jvk_ji = w_j,j + w_j,\gamma + w_\gamma,\gamma
! denom  = w_i,j + w_i,\nu+w_j,\gamma+w_\nu,\nu+w_\nu,\gamma+x_gamma,gamma
!
! initiate: ivk_ij=[w_ii]; jvk_ji=[w_jj]; denom=[w_ij]
!
! extradenom=[ ]
! binary loop vk: do i-j
!   ternary loop: do g=1,n   ------------------   g can be \nu, \gamma or both
!     if(g=i or g=j) cycle ternary loop
!     if(i is Toop in i-j-g) then  ...............g is \gamma
!       jvk_ij=[ jvk_ij , w_gg, w_jg ]
! denom will at the end have jvk_ji and ivk_ij added.  Add only w_ig
!       denom_ij = [ denom_ij, w_ig]
!       if(j is Toop in i-j-g) then ..............g is both \nu and \gamma
!         ivj_ji=[ ivk_ij, w_gg, w_ig, w_jg ]
!       endif
! there can have been previous \gamma or \nu, add extra w_\gamma,\nu
!       do h=1,size(extradenom)
!         denom_ij = [ denom_ij, w_gh ]
!       enddo
!       extradenom = [extradenom, g ]
!-----------
!     elseif(j is Toop in i-j-g) then ...........g is \nu
!       ivj_ji=      [ ivk_ij, w_gg, w_jg ]
!       denom_ij = [ denom_ij, w_gg, w_jg, w_ig ]
!     endif
!   enddo ternary loop
! enddo binary loop
!
!--------------------------- correct asymmetry:
!
! ONLY ONE TOOP ELEMENT PER TERNARY
!---------------------------------------------------------------
! This is previous OC version when I had correct asymmetries, asymm=TKK
! The asymmetric element here is 1
! Varkappa index:   1, summing quads: 
!   nomin: vk_12 =(w_11)/denom
!   nomin: vk_21 =(w_22+w_23+w_33)/denom
!         denom: = w_11+w_22+w_23+w_33 +w_12+w_13
!Varkappa index:   2, summing quads: 
!   nomin: vk_13 =(w_11)/denom
!   nomin: vk_31 =(w_33+w_23+w_22)/denom
!         denom: = w_11+w_33+w_23+w_22 +w_13+w_12
!Varkappa index:   3, summing quads: <<<<<<<<<<<<<<<<< no change
!   nomin: vk_23 =(w_22)/denom
!   nomin: vk_32 =(w_33)/denom
!         denom: = w_22+w_33 +w_23
!
!---------------------------------------------------------------
!
! This is previous OC version when I had correct asymmetries, asymm=KTK
! The asymmetric element here is 2
!   Varkappa index:   1, summing quads: 
!   nomin: vk_12 =(w_11+w_13+w_33)/denom
!   nomin: vk_21 =(w_22)/denom
!         denom: = w_11+w_13+w_33+w_22 +w_12+w_23
!Varkappa index:   2, summing quads:  <<<<<<<<<<<<<<<<< no change
!   nomin: vk_13 =(w_11)/denom
!   nomin: vk_31 =(w_33)/denom
!         denom: = w_11+w_33 +w_13
!Varkappa index:   3, summing quads: 
!   nomin: vk_23 =(w_22)/denom
!   nomin: vk_32 =(w_33+w_13+w_11)/denom
!         denom: = w_22+w_33+w_13+w_11 +w_23+w_12
!
!-------------------------------------------------------------   
!
! This is previous OC version when I had correct asymmetries, asymm=KKT
!Varkappa index:   1, summing quads:  <<<<<<<<<<<<<<<<< no change
!   nomin: vk_12 =(w_11)/denom
!   nomin: vk_21 =(w_22)/denom
!         denom: = w_11+w_22 +w_12
!Varkappa index:   2, summing quads: 
!   nomin: vk_13 =(w_11+w_12+w_22)/denom
!   nomin: vk_31 =(w_33)/denom
!         denom: = w_11+w_12+w_22+w_33 +w_13+w_23
!Varkappa index:   3, summing quads: 
!   nomin: vk_23 =(w_22+w_12+w_11)/denom
!   nomin: vk_32 =(w_33)/denom
!         denom: = w_22+w_12+w_11+w_33 +w_23+w_13
!   
!-----------------------------------------------------------

