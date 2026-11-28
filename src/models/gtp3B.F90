!
! gtp3B included in gtp3.F90
!
!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\
!>     6. Section: enter data
!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine store_element
!\begin{verbatim}
 subroutine store_element(symb,name,refstate,mass,h298,s298)
! Creates an element record after checks.
! symb: character*2, symbol (it can be a single character like H or V)
! name: character, free text name of the element
! refstate: character, free text name of reference state.
! mass: double, mass of element in g/mol
! h298: double, enthalpy difference between 0 and 298.14 K
! s298: double, entropy at 298.15 K
   implicit none
   CHARACTER*(*) symb,name,refstate
   DOUBLE PRECISION mass,h298,s298
!\end{verbatim}
   CHARACTER symb2*2,symb24*24
   integer knr(1),jl,jjj,kkk,nsl,loksp,lokph,nycomp,emodel
   double precision stoik(1)
   character ch1*1,model*24,phname*24,const(1)*24
   logical dummy
   if(.not.allowenter(1)) then
      gx%bmperr=4125
      goto 1000
   endif
   emodel=0
! check input data
100 continue
   call capson(symb)
   if(ucletter(symb(1:1))) then
      if(len(symb).ge.2) then
         if(ucletter(symb(2:2)) .or. symb(2:2).eq.' ') then
            goto 200
         endif
      else
         goto 200
      endif
   endif
! element name error, must be only letters (except /- already entered)
!   write(6,*)'new element not allowed ',symb,gx%bmperr
   gx%bmperr=4033
   goto 1000
200 continue
! check if element already entered
   symb2=symb(1:2)
!    write(*,202)'3B new element 1: ',symb,symb2
202 format(a,'"',a,'"',a,'"')
   reallynew: do jl=0,noofel
      if(symb2.eq.ellista(jl)%symbol) then
         gx%bmperr=4034
         goto 1000
      endif
   enddo reallynew
! element name is not really needed but must start with letter
!    write(*,12)symb,name,refstate,mass,h298,s298
!12  format('3B new_el: "',a,'"',a,'"',a,'"',3(1PE12.4))
   call capson(name)
   if(name(1:1).ne.' ') then
! allow empty element state
      if(.not.ucletter(name(1:1))) then
         gx%bmperr=4035
         goto 1000
      endif
   endif
300 continue
! reference state must start with letter, no other check
   call capson(refstate)
   if(refstate(1:1).ne.' ') then
! allow empty reference state
      if(.not.ucletter(refstate(1:1))) then
! error here when 1/2_MOLE_O2(G) etc ....
         model=refstate
         refstate='GAS_'//trim(model)
!         gx%bmperr=4036
!         goto 1000
      endif
   endif
400 continue
! mass, h298-h0 and s298  must not be negative
   if(mass.lt.zero) then
      gx%bmperr=4037
      goto 1000
   endif
   if(h298.lt.zero) then
      gx%bmperr=4038
      goto 1000
   endif
   if(s298.lt.zero) then
      gx%bmperr=4039
      goto 1000
   endif
! All OK, increment noofel and store values in record noofel
   noofel=noofel+1
   if(noofel.gt.maxel) then
      gx%bmperr=4040
      goto 1000
   endif
! ensure that symbol has no strange characters
!    write(*,202)'3B new element 1B: ',symb,symb2
   ellista(noofel)%symbol='  '
   ellista(noofel)%symbol=symb
   ellista(noofel)%name=name
   ellista(noofel)%ref_state=refstate
   ellista(noofel)%mass=mass
   ellista(noofel)%h298_h0=h298
   ellista(noofel)%s298=s298
   ellista(noofel)%status=0
   ellista(noofel)%alphaindex=noofel
! value 0 is H298, 1 H0, 2 G
   ellista(noofel)%refstatesymbol=0
! Now create corresponding species
   noofsp=noofsp+1
   if(noofel.gt.maxsp) then
      gx%bmperr=4041
      goto 1000
   endif
   ellista(noofel)%splink=noofsp
!   write(*,202)'3B new element 1C: ',symb,symb2
   symb24=' '
   symb24=symb2
!    write(*,77)symb,symb2,symb24
!77  format('3B new element 77: ',a,'"',a,'"',a,'"')
   splista(noofsp)%symbol=symb24
   splista(noofsp)%mass=mass
   splista(noofsp)%charge=zero
   splista(noofsp)%status=0
   splista(noofsp)%status=ibset(splista(noofsp)%status,SPEL)
   splista(noofsp)%alphaindex=noofsp
   splista(noofsp)%noofel=1
! allocate
   allocate(splista(noofsp)%ellinks(1))
   allocate(splista(noofsp)%stoichiometry(1))
   splista(noofsp)%ellinks(1)=noofel
   splista(noofsp)%stoichiometry(1)=one
! return with error code 0 i.e. no error
!    gx%bmperr=0
! rearrange ELEMENTS and SPECIES to maintain these in alphabetical order
   elements(noofel)=noofel
   call alphaelorder
   species(noofsp)=noofsp
   splista(noofsp)%quadindex=0
   call alphasporder
! As this is an element add the species to the component list of firsteq
!------------------------------------------------
! Beware that the alphabetical order may have changed. jjj used later
   jjj=ellista(noofel)%alphaindex
   if(jjj.lt.noofel) then
!      write(*,*)'3B TDB MUST HAVE ELEMENTS IN ALPHABETICAL ORDER!',jjj,noofel
      do kkk=noofel,jjj+1,-1
         firsteq%complist(kkk)%splink=firsteq%complist(kkk-1)%splink
         firsteq%complist(kkk)%phlink=firsteq%complist(kkk-1)%phlink
         firsteq%complist(kkk)%refstate=firsteq%complist(kkk-1)%refstate
         firsteq%complist(kkk)%tpref=firsteq%complist(kkk-1)%tpref
         firsteq%complist(kkk)%mass=firsteq%complist(kkk-1)%mass
      enddo
   else
      jjj=noofel
   endif
! %splink is location of species
   firsteq%complist(jjj)%splink=noofsp
   firsteq%complist(jjj)%phlink=0
! do not copy element reference state name here
   firsteq%complist(jjj)%refstate='SER (default)'
   firsteq%complist(jjj)%tpref(1)=2.9815D2
   firsteq%complist(jjj)%tpref(2)=1.0D5
! copy mass of component from species record
   firsteq%complist(jjj)%mass=mass
! check
!   call compmassbug(firsteq)
! NOTE jjj is used below when adding this element to reference phase
! also set the stoichiometry matrix, just the diagonal.  Also the inverse
   firsteq%compstoi(noofel,noofel)=one
   firsteq%invcompstoi(noofel,noofel)=one
!   write(*,*)'3B new_el: ',noofel,name,symb24
   nycomp=noofel
   if(noofel.eq.1) then
! create reference phase with index 0
!       phname='ELEMENT_REFERENCE_PHASE '
! if preblems this may be created several times ...
      phname='SELECT_ELEMENT_REFERENCE'
      nsl=1
      knr(1)=1
!      const(1)=name
      const(1)=symb24
      stoik(1)=one
      model='NON_MIXING'
      ch1='Z'
      call enter_phase(phname,nsl,knr,const,stoik,model,ch1,dummy,emodel)
      if(gx%bmperr.ne.0) goto 1000
! set phase hidden as it should never be included in calculations
      lokph=0
      phlista(lokph)%status1=ibset(phlista(lokph)%status1,phhid)
! add all additions ??
   else
! Add the element to the reference phase (phase 0) by extending the
! constituent list (and many other arrays)
      loksp=firsteq%complist(jjj)%splink
      call add_to_reference_phase(loksp)
      if(gx%bmperr.ne.0) goto 1000
   endif
   if(noofel.gt.0) then
! clear the nodata bit
      globaldata%status=ibclr(globaldata%status,GSNODATA)
   endif
!    if(gx%bmperr.ne.0) goto 1000
1000 continue
!    write(*,*)'3B created new species: ',noofsp,splista(noofsp)%symbol
   return
 END subroutine store_element
 
!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine enter_species
!\begin{verbatim}
 subroutine enter_species(symb,noelx,ellist,stoik)
! creates a new species
! symb: character*24, name of species, often equal to stoichiometric formula
! noelx: integer, number of elements in stoichiometric formula (incl charge)
! ellist: character array, element names (electron is /-)
! stoik: double array, must be positive except for electron.
   implicit none
   character symb*(*),ellist(*)*(*)
   integer noelx
   double precision stoik(*)
!\end{verbatim}
   double precision mass,charge
   integer elindex(10)
   integer loksp,noelxx,jl,jk
   if(.not.allowenter(1)) then
!      write(kou,11)
11    format('3B entering species may create problems',&
           ' when there are phases entered')
!      gx%bmperr=4125
!      goto 1000
   endif
   call capson(symb)
!   write(*,*)'3B Entering ',symb,noelx
   if(.not.ucletter(symb(1:1))) then
      gx%bmperr=4044
      goto 1000
   endif
   if(noelx.le.0 .or. noelx.gt.10) then
      gx%bmperr=4045
      goto 1000
   endif
! check if there is a period "." in the species, that is a common error!
   if(index(symb,'.').gt.0) then
      gx%bmperr=4044; goto 1000
   endif
! check symb is unique
!   call find_species_record(symb,loksp)
   call find_species_record_noabbr(symb,loksp)
   if(gx%bmperr.eq.0) then
! If we do not get error speces already entered !!
! strange error reading cadarache database, what is this? BoS 2020-01-30
!      do jl=1,noofsp
!         write(*,*)'3B entered species ',jl,splista(jl)%symbol
!      enddo
      gx%bmperr=4049; goto 1000
   endif
   mass=zero
   charge=zero
   noelxx=noelx
   checkel: do jl=1,noelx
      loopel: do jk=-1,noofel
         if(ellist(jl).eq.ellista(jk)%symbol) goto 200
      enddo loopel
! an unknown element
      gx%bmperr=4046
      goto 1000
200    continue
      elindex(jl)=jk
      if(jk.ge.0) then
!CCI : when GSVIRTUAL is added, negative stoichiometry is allowed (numerically) 
         if( (stoik(jl).lt.zero) .and. &
              (.not.btest(globaldata%status,GSVIRTUAL))) then
!CCI
            gx%bmperr=4047
            goto 1000
         else
            mass=mass+stoik(jl)*ellista(jk)%mass
         endif
      else
! this is the electron, save negative of stoick as charge negative
! the electron is not counted as "element" when storing
         charge=-stoik(jl)
         noelxx=noelxx-1
         if(jl.ne.noelx) then
! this must be the last element .... otherwise problem storing stoik
            gx%bmperr=4048
            goto 1000
         endif
      endif
!     write(6,*)'enter_species 2: ',symb,jl,mass,charge
   enddo checkel
! 2026-05-23: the no_multiple_species_of_same_element guard now lives in
! mqmqa_species (where cations are already resolved), since the rule is
! "reject a quad if any cation duplicates the element of a previously-used
! cation" -- which can only be evaluated for MQMQA quads, not for
! arbitrary species like O / O2.
   noofsp=noofsp+1
   if(noofsp.gt.maxsp) then
      gx%bmperr=4125
      goto 1000
   endif
! store species data
   splista(noofsp)%symbol=symb
   splista(noofsp)%mass=mass
   splista(noofsp)%charge=charge
   splista(noofsp)%alphaindex=noofsp
   splista(noofsp)%noofel=noelxx
   splista(noofsp)%status=0
! with MQMQA model this links species to quad index
   splista(noofsp)%quadindex=0
   if(charge.ne.zero) then
      splista(noofsp)%status=ibset(splista(noofsp)%status,SPION)
   endif
! allocate
   allocate(splista(noofsp)%ellinks(noelxx))
   allocate(splista(noofsp)%stoichiometry(noelxx))
   loop2: do jl=1,noelxx
      splista(noofsp)%ellinks(jl)=elindex(jl)
      splista(noofsp)%stoichiometry(jl)=stoik(jl)
!      write(*,12)noofsp,splista(noofsp)%ellinks(jl),&
!           splista(noofsp)%stoichiometry(jl)
12    format('3B species: ',2i5,F7.4)
   enddo loop2
! return with no error
   gx%bmperr=0
! add species last and rearrange
   species(noofsp)=noofsp
   call alphasporder
! NOTE the array spextra is allocated with AMEND SPECIES command
! error: continue would be a nice use of non-digit labels ....
1000 continue
!   write(*,*)'3B exit enter species: ',noofsp,splista(noofsp)%quadindex
   return
 END subroutine enter_species

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine enterphase
!\begin{verbatim}
  subroutine enterphase(cline,last)
! interactive entering of phase
    character cline*(*)
    integer last
!    type(gtp_equilibrium_data), pointer :: ceq
!\end{verbatim}
    character name1*24,text*256,name3*24,model*72,phtype*1,ch1*1,cmodel*72
    integer nsl,defnsl,icon,ll,jp,loop,entropymodel,jj,nend
    double precision sites(9)
    character (len=34) :: quest1='Number of sites on sublattice xx: '
! constituent indices in a phase
    integer, dimension(maxconst) :: knr
! array with constituents in sublattices when entering a phase
    character, dimension(maxconst) :: const*24
    logical once,dummy
!
! this is called from pmon or TDB file
    call gparcx('Phase name: ',cline,last,1,name1,' ','?Enter phase')
! ionic liquid require special sorting of constituents on anion sublattice
    call capson(name1)
! check legal phase name allowed
    if(.not.proper_symbol_name(name1,0)) then
       write(*,*)'3B Illegal phase name'; goto 1000
    endif
    defnsl=1
    if(name1(1:4).eq.'GAS ') then
       phtype='G'
       model='IDEAL'
    elseif(name1(1:7).eq.'LIQUID ') then
       phtype='L'
       model='RKM'
    elseif(name1(1:9).eq.'IONIC_LIQ') then
       phtype='L'
       model='I2SL'
       defnsl=2
    else
! default ....
       phtype='S'
       model='CEF'
    endif
! NEW question about model, passed on to enter_phase
    call gparcdx('Model: ',cline,last,1,cmodel,model,'?Enter phase model')
    if(buperr.ne.0) goto 900
    model=cmodel
    entropymodel=0
    call capson(model)
! defnsl is default number of sublattices
    if(model(1:5).eq.'I2SL ') then
       phtype='L'
       defnsl=2
    elseif(model(1:6).eq.'MQMQA ') then
       phtype='Q'
       entropymodel=2
       defnsl=1
    elseif(model(1:6).eq.'MQMQX ') then
! attempt to add new variant of the MQMQA model with complete excess model
       phtype='X'
       entropymodel=2
       defnsl=1
    elseif(model(1:4).eq.'QCE ') then
       entropymodel=3
       defnsl=1
    elseif(model(1:5).eq.'TISR ') then
       entropymodel=5
       defnsl=1
    elseif(model(1:5).eq.'SROT ') then
       entropymodel=6
       defnsl=1
    elseif(model(1:6).eq.'CVMCE ') then
       entropymodel=4
       defnsl=1
    endif
! We are here only when interactive entering of the model!
!    write(*,*)'gtp3B debug 1: ',trim(model),xtdbmqmqa
    sites=one
!    write(*,*)'3B model: ',trim(model),'  ',phtype
    if(model(1:6).eq.'IDEAL ' .or. model(1:4).eq.'RKM ' .or. &
         model(1:5).eq.'SROT ' .or. &
         model(1:5).eq.'TISR ' .or. model(1:6).eq.'CVMCE ' .or. &
         model(1:4).eq.'QCE ' .or. model(1:6).eq.'MQMQA ' .or. &
         model(1:6).eq.'MQMQX ') then
! ideal, regular and quasichemical models have 1 sublattice with 1 site
       nsl=1
    elseif(model.eq.'I2SL ') then
! I2SL has tw0 sublattices with variable number of sites
       nsl=2
    else
       call gparidx('Number of sublattices: ',cline,last,nsl,defnsl,&
            '?Enter phase subl')
       if(buperr.ne.0) goto 900
    endif
    if(nsl.le.0) then
       write(kou,*)'At least one configurational space!!!'
       goto 1000
    elseif(nsl.ge.10) then
       write(kou,*)'Maximum 9 sublattices'
       goto 1000
    endif
! these checks are redundant?
!    if((model(1:4).eq.'QCE ' .or. model(1:6).eq.'MQMQA ') .and. nsl.ne.1) then
    if((model(1:4).eq.'QCE ' .or. model(1:4).eq.'MQMQ') .and. nsl.ne.1) then
       write(*,*)'The liquid quasichemical model has two sites'
       gx%bmperr=4399; goto 1000
    elseif(model(1:5).eq.'I2SL ' .and. nsl.ne.2) then
       write(*,*)'A ionic liquid model must have two sublattices'
       gx%bmperr=4399; goto 1000
    endif
    icon=0
    sloop: do ll=1,nsl
! 'Number of sites on sublattice xx: '
!  123456789.123456789.123456789.123
!       write(*,*)'3B model5: "',trim(model),'"'
       if(model(1:4).eq.'RKM ' .or. model(1:6).eq.'IDEAL ') then
! ideal and RKM models have one set of sites with 1 place ...
          sites(1)=one
       elseif(model(1:4).eq.'QCE ' .or. model(1:6).eq.'CVMCE ' .or. &
            model(1:5).eq.'SROT ') then
          call gparrdx('Number of bonds: ',cline,last,sites(1),6.0D0,&
               'Enter phase bonds')
          if(buperr.ne.0) goto 900
       elseif(model(1:4).eq.'MQMQ') then
! this model has quadruplets as independent fractions and use
! excess models with asymmetric composition depdent variables
          sites(1)=1.0d0
       elseif(model(1:5).ne.'I2SL ') then
! For all other models ask for sublattuces and sites
          once=.true.
4042      continue
          write(quest1(31:32),4043)ll
4043      format(i2)
          call gparrdx(quest1,cline,last,sites(ll),one,&
               '?Enter phase sites')
          if(buperr.ne.0) goto 900
          if(sites(ll).le.1.0D-6) then
             write(kou,*)'Number of sites must be larger than 1.0D-6'
             if(once) then
                once=.false.
                goto 4042
             else
                goto 1000
             endif
          endif
       endif
! Now ask for constituents, special for MQMQA and MQMQX
! All quadrupoles, each followed by bonds?
! input looks line NA/O 3 6 NA/F 6 6 NA,SI/O 3 12 6 SI/F,O 6 3 1.5   etc
!       write(*,*)'gtp3B debug 2: ',model,xtdbmqmqa
!       if((model(1:4).eq.'MQMQA '             .not.xtdbmqmqa) then
       if(model(1:4).eq.'MQMQ' .and. .not.xtdbmqmqa) then
! entering MQMQA constituent with the phase no longer possible
!
          write(*,*)'gtp3B error entering MQMQA constituents with phase'
          gx%bmperr=4399; goto 1000
!
! this code was used when MQMQA species were entered together with the phase
! but this is no longer possible to enter interactively, only by database
          loop=0
          mqmqloop: do while(.true.)
             call gparcx('MQMQA quadrupoles: ',cline,last,5,text,' ',&
                  '?Enter phase constit')
             if(text(1:1).eq.' ') exit mqmqloop
             write(*,*)' *** reading mqmqa_constituents',trim(text)
!             write(*,*)'3B mqmqa quads: ',trim(text)
! clear any previous content in const
             const=' '
! -nend set to 0 at first call, then incremented for each FNN endmember found
             call mqmqa_constituents(text,const,nend,loop)
             if(gx%bmperr.ne.0) goto 1000
             loop=1
          enddo mqmqloop
          if(gx%bmperr.ne.0) goto 1000
          if(nend.le.0) then
             write(*,*)'3B MQMQA phase has no constituents'
             gx%bmperr=4399; goto 1000
          endif
! After entering all quadruplets
! this replaces species locations in the quadrupoles by endemember indices
!          write(*,*)'3B const: ',trim(const(loop),loop=1,)
! in mqmqa_rearrance const is an arry const(*)*24 .....
          call mqmqa_rearrange(const)
          if(gx%bmperr.ne.0) goto 1000
          knr=mqmqa_data%nconst
          goto 4100
       elseif(model(1:6).eq.'MQMQA ') then
! this code used when MQMQA species are entered separately
          write(*,*)'MQMQA constituent entered explicitly'
          gx%bmperr=1000; goto 1000
       endif
!
! This can require several lines, to allow that use 4 which means up to ;
       once=.true.
4045   continue
       if(nsl.eq.1) then
          call gparcx('Constituents: ',cline,last,4,text,';',&
               '?Enter phase constit')
       elseif(model(1:5).eq.'I2SL ') then
          if(ll.eq.1) then
             call gparcx('Cation constituents: ',&
                  cline,last,4,text,';','?Enter phase constit')
          else
             call gparcx('Anions and neutals constituents: ',&
                  cline,last,4,text,';','?Enter phase constit')
          endif
       else
!          write(*,'(a,i2)')'Give for sublattice ',ll
          write(*,'(a,i2)')'Constituents in sublattice ',ll
          call gparcx('Constituents: ',&
               cline,last,4,text,';','?Enter phase constit')
       endif
       if(buperr.ne.0) goto 900
       if(text(1:1).eq.';') then
! the user has not specified any constituents          
          if(once) then
             write(*,*)'3B No constituents? Try again'
             once=.false.; goto 4045
          else
             write(*,4057)
4057         format('3B There must be at least one constituent in',&
                  ' each sublattice')
             goto 1000
          endif
       endif
       knr(ll)=0
       jp=1
4047   continue
       if(eolch(text,jp)) goto 4049
       if(model(1:5).eq.'I2SL ' .and. ll.eq.1 &
            .and. knr(1).eq.0) then
! a very special case: a single "*" is allowed on 1st sublattice for ionic liq
          if(text(jp:jp).eq.'*') then
             icon=icon+1
             const(icon)='*'
             knr(1)=1
             cycle sloop
          endif
       endif
       call getname(text,jp,name3,1,ch1)
       if(buperr.eq.0) then
          icon=icon+1
          const(icon)=name3
          knr(ll)=knr(ll)+1
!          write(*,66)'constituent: ',knr(ll),icon,jp,const(icon)
66        format(a,3i3,a)
! increment jp to bypass a separating , 
          jp=jp+1
          goto 4047
       elseif(once) then
!          write(kou,*)'Input error ',buperr,', at ',jp,', please reenter'
          buperr=0; once=.false.; goto 4045
       else
          goto 1000
       endif
       buperr=0
4049   continue
    enddo sloop
4100 continue
    write(*,*)'3B enterphase call enter_phase',knr(1),mqmqa_data%nconst
    call enter_phase(name1,nsl,knr,const,sites,model,phtype,dummy,entropymodel)
    if(gx%bmperr.ne.0) goto 1000
900 continue
    if(buperr.ne.0) gx%bmperr=buperr
1000 continue
!    write(*,*)'3B leave enterphase'
    return
  end subroutine enterphase

!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/

!\addtotable subroutine enter_phase
!\begin{verbatim}
! NEW VERSION WITH MQMQA CONSTITUENTS ENTERED BEFORE PHASE INITIALLY
 subroutine enter_phase(name,nsl,knr,const,sites,model,phtype,warning,emodel)
! creates the data structure for a new phase
! name: character*24, name of phase
! nsl: integer, number of sublattices (range 1-9)
! knr: integer array, number of constituents in each sublattice
! const: character array, constituent (species) names in sequential order
! sites: double array, number of sites on the sublattices
! model: character, some fixed parts, some free text
! phtype: character*1, specifies G for gas, L for liquid, X for new MQMQA
! emodel: for entropy model and maybe more
! THING TO FIX: an I2SL phase with no cations should be accepted but
! as a regular solution with 1 site for neutrals, no anions allowed!
! When reading the database the first sublattice will be empty
! Added nullifying toptoop
   implicit none
   character name*(*),model*(*),phtype*(*)
   integer nsl,emodel
   integer, dimension(*) :: knr
   double precision, dimension(*) :: sites
   character, dimension(*) :: const*(*)
   logical warning
!\end{verbatim}
   type(gtp_phase_add), pointer :: addrec
   character ch1*1,conname*24
   double precision formalunits,endch
   integer kconlok(maxconst),kalpha(maxconst),iord(maxconst),klok(maxconst)
   integer iva(maxconst),endm(maxsubl),endm0(maxsubl+1)
   logical externalchargebalance,tupix
   integer iph,kkk,lokph,ll,nk,jl,jk,mm,lokcs,nkk,nyfas,loksp,tuple,bothcharge
   integer s1,mqm1(20),mqm2(20),s2,s3,s4,s5,minus,s8,iq
   integer, allocatable :: tmpcon(:,:),pmap(:),tmppin(:),tmpc2s(:,:)
   double precision, allocatable :: tmpqfn(:),tmpsto(:,:),tmptot(:),tmppp(:,:)
   integer old_p,new_p,jj
! 2026-05-11: canonical (AA, AB, BB, ...) sort scratch space
   integer :: can_a(maxconst),can_b(maxconst),perm(maxconst)
! Claude 2026.11.06: anion sort keys for several anions, ncq cations in quad
   integer :: can_c(maxconst),can_d(maxconst),ncq
   integer :: found_k,nclen
   integer, allocatable :: tmpcl(:)
!
   character*24 connames(100)
!   type(gtp_phase_data), pointer :: phrec
! logicals for models later stored in phase record
   logical i2sl,QCE,uniquac,mqm,clusterr,nocations,cvmtfs,cvmtfl
! csfree and highcs for finding phase_varres record
   if(.not.allowenter(2)) then
      gx%bmperr=4125
      goto 1000
   endif
!
!   write(*,*)'3B In enter_phase ',trim(name),nsl,knr(1)
! if I2SL phase with no cation
!   if(nsl.eq.2) write(*,'(i3,2x,2i3)')'3B phase: ',nsl,knr(1),knr(2)
!   if(emodel.ne.0) then
!      write(*,'(a,3i5,F7.3)')'3B emodel phase: ',emodel,nsl,knr(1),sites(1)
!   endif
   i2sl=.FALSE.
   QCE=.FALSE.
   mqm=.FALSE.
   uniquac=.FALSE.
!   write(*,4)trim(name),nsl,(const(jk),jk=1,nsl)
4  format('3B In enter_phase: ',a,2x,i1,' "',9a,'"')
! phase with tetrahedron CVM configurational entropy
   cvmtfs=.FALSE.
   cvmtfl=.FALSE.
! this will be set to TRUE if no cations for the I2SL liquid.
! changes are needed also when calculating with such a liquid
   nocations=.FALSE.
! check input
   call capson(name)
!   if(.not.ucletter(name)) then
   if(.not.proper_symbol_name(name,0)) then
      write(*,*)'3B Error for phase name: ',name(1:min(24,len(name)))
      gx%bmperr=4053; goto 1000
   endif
! name unique?
   call find_phase_by_name_exact(name,iph,kkk)
!   write(6,*)'new phase 1A ',name,nsl,gx%bmperr,const(1)
   if(gx%bmperr.eq.0) then
! if phase found then error as name not unique ... but check explicitly
      lokph=phases(iph)
      if(name.eq.phlista(lokph)%name) then
         gx%bmperr=4054
         goto 1000
      endif
! name was not exactly the same, accept this phase name also
   else
      gx%bmperr=0
   endif
! Check above confirm new phase is not abbreviation of existing phases, now
! add check that no existing phase is an abbreviation of the new phase name
   ambig2: do ll=1,noofph
      nk=len_trim(phlista(ll)%name)
      if(name(1:nk).eq.trim(phlista(ll)%name)) then
         write(*,63)trim(phlista(ll)%name),trim(name)
63       format(/'3B WARNING: An existing phase "',a,&
              '" is short for new phase "',a,'"'/&
              'Phase names should be unique')
! This is for warning about when reading TDB files
         warning=.TRUE.
!         gx%bmperr=4054; goto 1000
      endif
   enddo ambig2
   if(nsl.lt.1 .or. nsl.gt.maxsubl) then
      gx%bmperr=4056
      goto 1000
   endif
   site1: do ll=1,nsl
      if(sites(ll).le.zero) then
!        write(6,*)' new phase 1B: ',name,ll,nsl,sites(ll)
         gx%bmperr=4057
         goto 1000
      endif
   enddo site1
   nk=0
   knrtest: do ll=1,nsl
      if(knr(ll).lt.1 .or. knr(ll).gt.maxconst) then
         write(*,*)'3B enter phase error:',ll,knr(ll),maxconst
         gx%bmperr=4058; goto 1000
      endif
      if(ll.ge.2 .and. knr(ll).gt.maxcons2) then
         gx%bmperr=4059; goto 1000
      endif
      nk=nk+knr(ll)
   enddo knrtest
   nkk=nk
!   write(6,*)'3B enter_phase 3: ',name,nsl,nkk,noofsp
! set bit for quasichemical and ionic liquid model!
   call capson(model)
!   write(*,'(a,a,2x,a)')'gtp3B line 724 model7: ',trim(model),phtype
   if(model(1:5).eq.'I2SL ') then
      i2sl=.TRUE.
   elseif(model(1:4).eq.'QCE ') then
      QCE=.TRUE.
   elseif(model(1:6).eq.'MQMQA ' .or. phtype.eq.'X') then
! FactSage modified quasichemical model
!      write(*,*)'3B entering MQMQA phase',nk
      mqm=.TRUE.
! we must call mqmqa_rearrange to fix mqmqa constituents ...
! const is an array with the names of all constituents of the mqmqa phase
!      write(*,13)(trim(const(ll)),ll=1,nk)
13    format('3B MQMQA const: ',10(a,1x))
      call mqmqa_rearrange(const)
!      write(*,*)'3B in enter_phase, back from mqmqa_rearrange'
      if(gx%bmperr.ne.0) goto 1000
   elseif(model(1:8).eq.'UNIQUAC ') then
      uniquac=.TRUE.
      write(*,7)
7     format('3B With this model some of the following questions'&
           ' are irrelevant'/'but kept for compatibility with other models')
   elseif(model(1:7).eq.'CVMTFS ') then
! FCC tetrahedron model without LRO (ABBB, AABA, ABAA and BAAA same)
      cvmtfs=.TRUE.
   elseif(model(1:7).eq.'CVMTFL ') then
! FCC tetrahedron model with LRO (max 2 elements)
      cvmtfl=.TRUE.
   endif
   externalchargebalance=.false.
! CVMTFS creates its own set of constituents in a special subroutine
   if(cvmtfs) then
!      write(*,*)'3B creating CVMTFS constituents',knr(1)
! This will create new set of constituents!
      call enter_cvmtfs_phase(name,nsl,knr,const)
      if(gx%bmperr.ne.0) goto 1000
! sort the phase in its place, create varres record etc
      nkk=knr(1)
      sites(1)=one
! set below
!      phlista(lokph)%status1=bset(phlista(lokph)%status1,PHSRO)
!      write(*,*)'3B exit cvmtfs: ',nsl,nkk,knr(1)
!      goto 370
   endif
! check constituents
   constest: do jl=1,nkk
      if(jl.eq.1 .and. i2sl) then
! in this case * is allowed on first sublattice!!
         if(const(1)(1:2).eq.'* ') then
            kalpha(jl)=-99
            kconlok(jl)=-99
            cycle constest
         endif
      endif
      call capson(const(jl))
!      write(6,297)'3B enter_phase constituent: ',jl,const(jl),nkk
      iq=index(const(jl),'-Q')
      if(iq.gt.0) then
         iq=iq+1
      else
         iq=min(len_trim(const(jl))+1,len(const(jl)))
      endif
      findspecies: do jk=1,noofsp
! why not use any of the several find_species_xyz variants here???
!         write(*,*)'3B iq "',const(jl)(1:iq),'" = "',&
!              splista(jk)%symbol(1:iq),'" ',iq
         if(const(jl)(1:iq).eq.splista(jk)%symbol(1:iq)) then
!            write(*,*)'3B at new constituent 300: ',noofsp,jk,const(jl)
            goto 300
         endif
      enddo findspecies
!      write(6,297)' enter_phase constituent error: ',jl,const(jl),jk,nkk
!297 format(a,i3,'>',A,'<',2i3)
!      write(kou,*)'3B Unknown constituent, name must be exact: "',&
!           trim(const(jl)),'"'
      gx%bmperr=4051
      goto 1000
! found species,
300   continue
!      write(*,*)'3B constituents entered '
! check for duplicates in same sublattice
      kalpha(jl)=splista(jk)%alphaindex
      ll=1
      mm=1
      nk=knr(1)
310   continue
      if(jl.gt.nk) then
         if(ll.lt.nsl) then
            ll=ll+1
            mm=nk+1
            nk=nk+knr(ll)
            goto 310
         else
            write(*,*)'3B Impossible: constituent index outside range!'
            gx%bmperr=4257; goto 1000
         endif
      else
         do mm=mm,jl-1
!            write(*,314)mm,jl,kalpha(mm),kalpha(jl),&
!                 const(jl)(1:len_trim(const(jl))),name(1:len_trim(name))
314         format('3B Species: ',4i4,' "',a,'" in ',a)
            if(kalpha(mm).eq.kalpha(jl)) then
               write(*,315)trim(name),trim(const(jl)),ll
315            format(' *** Error, the ',a,' phase has constituent ',a,&
                    ' twice in sublattice ',i2)
               gx%bmperr=4258; goto 1000
            endif
         enddo
      endif
! for quasichemical model check that costituents with name 'QC_' has 2 elements
      if((QCE .or. mqm) .and. const(jl)(1:3).eq.'QC_') then
         if(splista(jk)%noofel.ne.2) then
            write(*,*)'Quasichemical mixing constituent must have 2 elements'
            gx%bmperr=4399; goto 1000
         endif
      endif
      kconlok(jl)=jk
!     write(6,73)'3B enter_phase 4B: ',jl,const(jl),jk,kconlok(jl),kalpha(jl)
73   format(A,i3,1x,A6,3I3)
! mark that PHEXCB bit must be set if species has variable charge 
      if(splista(jk)%charge.ne.zero) then
         externalchargebalance=.true.
      endif
   enddo constest
! we should have the check if the phase can be neutral here ....
! a phase with net charge is automatically suspended later ...
!--------------------------------------------------------------------------
370 continue
! the first phase entered is the reference phase created by init_gtp
   if(noofph.eq.0 .and. phtype(1:1).eq.'Z') then
! phtyp=Z is the reference phase
      nyfas=0
   else
! sort the phase in alphabetical order but always gas (if any) first
! then liquids specified by the phtype letter (G, L, etc)
      noofph=noofph+1
!      if(nyfas.gt.size(phlista)) then
      if(noofph.gt.size(phlista)) then
!         write(*,*)'3B Too many phases: ',noofph
         gx%bmperr=4259; goto 1000
      endif
      nyfas=noofph
   endif
! inititate all data in phlista to try to remove problems with step1
   if(nyfas.gt.0) call init_phlista(nyfas)
   phlista(nyfas)%name=name
   phlista(nyfas)%status1=0
!   write(*,*)'3B i2sl?',i2sl
   ionliq: if(i2sl) then
! the external charge balance set above, not needed
!      write(*,*)'3B  *** ionic liquid entered!!!'
      externalchargebalance=.FALSE.
! ionic liquid may have phtype='Y', change that to L
      if(phtype(1:1).eq.'Y') phtype(1:1)='L'
      if(nsl.ne.2) then
! if entered with only one sublattice then no cations and only neutrals!!
         write(*,*)'3B Ionic liquid must have 2 sublattices'
         gx%bmperr=4255; goto 1000
      endif
      phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHIONLIQ)
! constituents in ionic liquid must be sorted in a special way
      call sort_ionliqconst(lokph,0,knr,kconlok,klok)
      if(gx%bmperr.ne.0) goto 1000
   else ! else link is for all other phases except ionic liquid
! external chargebalance THIS SET BELOW
!      if(externalchargebalance) &
!           phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHEXCB)
! sort the constituents in each sublattice according to alphaspindex
!  write(6,70)5,(kalpha(i),i=1,nkk)
!  write(6,70)5,(kconlok(i),i=1,nkk)
!70    format('enter_phase ',I2,': ',20I3)
      nk=1
      sort1: do ll=1,nsl
         call sortin(kalpha(nk),knr(ll),iord(nk))
         if(buperr.ne.0) then
            gx%bmperr=buperr
            goto 1000
         endif
! iord(nk+1:nk+knr(ll)) has numbers 1..knr(ll), add on nk-1 to these
! to be in parity with index of kalpha(nk+1:nk+knr(ll))
         adjust: do mm=0,knr(ll)-1
            iord(nk+mm)=iord(nk+mm)+nk-1
         enddo adjust
         nk=nk+knr(ll)
      enddo sort1
!  write(6,70)6,(kalpha(i),i=1,nkk)
!  write(6,70)6,(kconlok(iord(i)),i=1,nkk)
! in constituent record store kconlok(iord(i))
! verify we can find species name ...
!  test7: do kk=1,nkk
!    write(6,71)kk,iord(kk),kconlok(iord(kk)),splista(kconlok(iord(kk)))%symbol
!71 format('enter_phase 7: ',3I3,1x,A)
!  enddo test7
      do jl=1,nkk
         klok(jl)=kconlok(iord(jl))
      enddo
   endif ionliq
!----------------------------------------
!   write(6,79)8,name,(klok(kk),kk=1,nkk)
79    format('enter_phase ',I2,': ',A6,10I3)
   ch1=phtype(1:1)
   call capson(ch1)
! sort the phase in alphabetical but order but first gas, then liquid etc
! legal values of ch1 is G, L, S and C (gas, liquid, solution, compound)
!   write(*,*)'3B phase byte: ',ch1
   if(ch1.eq.'G') then
      phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHGAS)
      model='ideal'
   elseif(ch1.eq.'L' .or. ch1.eq.'Q' .or. ch1.eq.'X') then
! i2sl had phtype changed to L above, Q and X is the MQMQA model ??
      phtype(1:1)='L'
      phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHLIQ)
   endif
! Handle option F and B for permutations
   if(ch1.eq.'F') then
!      write(*,*)'3B Setting PHFORD bit'
      phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHFORD)
!      call set_phase_status_bit(lokph,PHFORD)
   elseif(ch1.eq.'B') then
!      write(*,*)'3B Setting PHBORD bit'
      phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHBORD)
!      call set_phase_status_bit(lokph,PHBORD)
   endif
! :I is used by TC to indicate charge balance needed, ignore
   if(ch1.eq.' ' .or. ch1.eq.'I') ch1='S'
!   ch1='S'
   phlista(nyfas)%phletter=ch1
   phlista(nyfas)%models=model
!   if(nyfas.eq.0) then
!      continue
!   else
! to force the MQMQA phase be treated as liquid in the alphabetical order ,,,
!   write(*,*)'3B line 953 enter phase: "',ch1,'" ',mqm
   if(mqm) then
      phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHMQMQA)
      if(ch1.eq.'X') then
! if ch1=X then set PHMQMQX for a more advanced excess model 
         phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHMQMQX)
      endif
!      write(*,960)ch1,mqm
960   format('gtp3B line 960: "',a,'" ',l2)
   endif
   if(nyfas.gt.0) then
      call alphaphorder(tuple)
      phlista(nyfas)%nooffs=1
   else
! uninitiated below for reference phase
      tuple=0
   endif
   phlista(nyfas)%noofsubl=nsl
   allocate(phlista(nyfas)%nooffr(nsl))
! sites stored in phase_varres
!   allocate(phlista(nyfas)%sites(nsl))
   formalunits=zero
   do ll=1,nsl
      phlista(nyfas)%nooffr(ll)=knr(ll)
      formalunits=formalunits+sites(ll)
   enddo
!   write(*,*)'3B enter_phase 8x: ',nyfas,nkk,mqmqa_data%nconst
!   if(mqmqa_data%nconst.ne.nkk) then
!      write(*,*)'3B problem with constituents: ',nkk,mqmqa_data%nconst
!      nkk=mqmqa_data%nconst
!   endif
   phlista(nyfas)%tnooffr=nkk
!   write(*,*)'3B enter_phase 8y: ',nyfas,phlista(nyfas)%tnooffr
! create constituent record
   jl=nkk
!   write(*,327)ch1,jl
327 format('3B line 997 creating constituent list: "',a,'" ',i4)
   call create_constitlist(phlista(nyfas)%constitlist,nkk,klok)
!
!   write(*,329)ch1,size(phlista(nyfas)%constitlist),mqmqa_data%nconst
329 format('3B back from create_constitlist: "',a,'" ',4i4)
   if(gx%bmperr.ne.0) goto 1000
! in phase_varres we will indicate the VA constituent, indicate in iva
   valoop: do jl=1,nkk
      iva(jl)=0
      loksp=phlista(nyfas)%constitlist(jl)
      if(loksp.gt.0) then
! ionic liquid can have a wildcard */-99 as constituent in first sublattice
         if(btest(splista(loksp)%status,SPVA)) iva(jl)=ibset(iva(jl),CONVA)
      endif
   enddo valoop
!   write(*,32)'3B phase 14A: ',nyfas,(phlista(nyfas)%constitlist(ll),ll=1,nkk)
32  format(a,i3,50(i3))
!    write(*,33)nkk,(iva(i),i=1,nkk)
!33 format('3B enter_phase 14B: ',i3,2x,10i3)
!   nprop=10
!   write(*,*)'3B enter_phase parrecords: ',lokcs,nkk,trim(name)
   call create_parrecords(nyfas,lokcs,nsl,nkk,maxcalcprop,iva,firsteq)
!   write(*,*)'3B enter_phase 15: ',nyfas,lokcs,&
!        size(firsteq%phase_varres(lokcs)%yfr)
   if(gx%bmperr.ne.0) goto 1000
! zero array of pointer to phase_varres record, then set first
   phlista(nyfas)%linktocs=0
   phlista(nyfas)%linktocs(1)=lokcs
   phlista(nyfas)%noofcs=1
   firsteq%phase_varres(lokcs)%phlink=nyfas
   firsteq%phase_varres(lokcs)%prefix=' '
   firsteq%phase_varres(lokcs)%suffix=' '
! Initiated to total number of sites, will be updated in set_condition
   firsteq%phase_varres(lokcs)%abnorm(1)=formalunits
! ncc no longer part of this record
!   firsteq%phase_varres%ncc=nkk
! zero the phstate (means entered and not known (unknown) if stable)
   firsteq%phase_varres(lokcs)%phstate=0
! sites must be stored in phase_varres
!   if(QCE) then
   if(model(1:5).eq.'TISR ' .or. model(1:6).eq.'CVMCE ' .or. &
        model(1:5).eq.'SROT ' .or. &
        model(1:4).eq.'QCE ' .or. model(1:6).eq.'MQMQA ' .or. &
        model(1:6).eq.'MQMQX ') then
! very special, we have a quasichemical model, the bonds are in sites(1)
! copy them also to qcbonds
! HM, confusion ... now I store bonds in sites(1) ....2021/02/17
      firsteq%phase_varres(lokcs)%qcbonds=sites(1)
!      firsteq%phase_varres(lokcs)%qcbonds=one
! in MQMQA all quads share a single set of sites although quad species
! are formally mixing on a two sublattices with one site each
!      firsteq%phase_varres(lokcs)%sites(1)=2.0D0
      firsteq%phase_varres(lokcs)%sites(1)=one
! Maybe also set %abnorm ??a?
! %abnorm is moles of atoms per formula units (varies with composition)
! NOTE %amfu is moles of formula unit of the phase
      firsteq%phase_varres(lokcs)%abnorm(1)=one
!      write(*,*)'3B MQMQA special abnorm: ',sites(1),one
!      write(*,'(a,a,": ",2F7.3)')'3B qcbonds ',model(1:5),sites(1),&
!           firsteq%phase_varres(lokcs)%qcbonds
   else
      do ll=1,nsl
         firsteq%phase_varres(lokcs)%sites(ll)=sites(ll)
      enddo
! this is the model for tetrahedron FCC with just SRO (reduced set of clusters)
      if(model(1:7).eq.'CVMTFS ') then
         phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHSSRO)
      endif
      if(model(1:7).eq.'CVMTFL ') then
         phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHCVMTFL)
      endif
   endif
! make sure status word and some other links are set
   firsteq%phase_varres(lokcs)%status2=0
   firsteq%phase_varres(lokcs)%phtupx=tuple
! set link to lokcs in phase tuple!
!   phasetuple(tuple)%lokvares=lokcs
!   write(*,*)'3B new phase tuple: ',nyfas,lokcs,tuple
! If one has made NEW the links are not always zero
! set some phase bits (PHGAS and PHLIQ set above)
! external charge balance etc.
!   goto 600
! ------------------------------------------------------------
! code below moved here to avoid entring phases with net charge
   bothcharge=0
!   write(*,*)'3B external charge balance? ',externalchargebalance
   if(externalchargebalance) then
      kkk=0
      bothcharge=-100
! do not set PHEXCB if all endmembers have zero charge  m2o3(Ce+3,La+3)2(O-2)3
      jl=1
      endch=zero
      do ll=1,nsl
         endm0(ll)=jl
         endm(ll)=jl
         jk=phlista(nyfas)%constitlist(jl)
         endch=endch+splista(jk)%charge*sites(ll)
         jl=jl+phlista(nyfas)%nooffr(ll)
      enddo
      endm0(nsl+1)=phlista(nyfas)%tnooffr+1
500   continue
!      write(*,*)'3B checking external chargebalance for: ',trim(name),&
!           btest(phlista(nyfas)%status1,PHEXCB)
      if(abs(endch).gt.1.0D-6) then
! A clumsy check, with ZRO2_TETR we may have (U+4)1(O-2,VA)2
! with one neutral and one charged (+4) endmember. It should be allowed ...
! We will set this bit any time but we have to check if the phase have
! endmembers with both charges
!         write(*,*)'3B charge balance needed for ',trim(name),endch
         phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHEXCB)
         if(bothcharge.eq.-100) then
            if(endch.lt.zero) then
               bothcharge=-1
            else
               bothcharge=1
            endif
         elseif(bothcharge.lt.0) then
            if(endch.gt.zero) bothcharge=0
         else
            if(endch.lt.zero) bothcharge=0
         endif
      else
! kkk counts number of neutral endmembers
         kkk=kkk+1
      endif
      ll=nsl
510   continue
      if(endm(ll).lt.endm0(ll+1)-1) then
         jk=phlista(nyfas)%constitlist(endm(ll))
         endch=endch-splista(jk)%charge*sites(ll)
         endm(ll)=endm(ll)+1
         jk=phlista(nyfas)%constitlist(endm(ll))
         endch=endch+splista(jk)%charge*sites(ll)
         goto 500
      elseif(ll.gt.1) then
         jk=phlista(nyfas)%constitlist(endm(ll))
         endch=endch-splista(jk)%charge*sites(ll)
         endm(ll)=endm0(ll)
         jk=phlista(nyfas)%constitlist(endm(ll))
         endch=endch+splista(jk)%charge*sites(ll)
         ll=ll-1
         goto 510
      endif
!      write(*,*)'3B charge balance not needed for ',trim(name)
!      goto 530
! jump here if any endmember has a net charge
!520   continue
! jump here if all neutral
!530   continue
   endif
! if a phase with charged constituents cannot be neutral suspend it
! If bothcharge=0 no charged endmember or there are both + and - charges,
!           do not suspend
! If bothcharge=-100 there are no charged endmember, do not suspend
! If kkk>0 there is at least one neutral, do not suspend
   if(bothcharge.ne.0) then
      if(kkk.eq.0) then
         write(*,531)trim(name),bothcharge,nkk
531      format('3B *** WARNING: the phase ',a,2i5,' suspended'/&
              14x,'as it cannot be electrically neutral')
         firsteq%phase_varres(lokcs)%phstate=PHSUS
      endif
   endif
!--------------------------------------- end moved
600 continue
! set net charge to zero
   firsteq%phase_varres(lokcs)%netcharge=zero
   if(nsl.eq.1) then
      if(.not.uniquac) then
! if no sublattices set ideal bit.  Will be cleared if excess parameter entered
         phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHID)
      endif
   endif
   if(nkk.eq.nsl) then
! as many constiuents as sublattice, compound with fix composition
      phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHNOCV)
   endif
! quasichemical liquid: indicate status bit for bond clusters in phase_varres 

!   write(*,*)'3B line 1168 code to initiallaze MQMQA, test variable mqm?',&
!        mqm,btest(phlista(lokph)%status1,PHMQMQX)

   if(QCE) then
! clear the ideal bit, the corrected quasichemical model (Hillert et al)
      phlista(nyfas)%status1=ibclr(phlista(nyfas)%status1,PHID)
      clusterr=.TRUE.
      do jk=1,size(phlista(nyfas)%constitlist)
! indexing is tricky ...
         ll=phlista(nyfas)%constitlist(jk)
         if(splista(ll)%symbol(1:3).eq.'QC_') then
            firsteq%phase_varres(lokcs)%constat(jk)=&
                 ibset(firsteq%phase_varres(lokcs)%constat(jk),CONQCBOND)
            write(*,*)'3B setting bond cluster bit',jk,CONQCBOND
            clusterr=.FALSE.
         endif
      enddo
      if(clusterr) then
         write(*,*)'3B Phase with QCE model without any clusters "CQ_" !'
         gx%bmperr=4399
      endif
      phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHQCE)
      phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHLIQ)
   elseif(mqm) then
!============================= start of MQMQA constituents
! NOTE the same element may be part of several primary quads: U+3 U+4 U+6
! each must have a separate cation index!!
!      write(*,*)'3B entering MQMQA phase',mqm,mqmqa_data%nconst
      phlista(nyfas)%status1=ibclr(phlista(nyfas)%status1,PHID)
! set the globaldata$mqmqa1 if MQMQX, I do not remember wahy ........
      globaldata%mqmqa1=1.0D4
!      write(kou,*)'3B setting globaldata%mqmqa1',globaldata%mqmqa1
!      phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHFACTCE)
!      write(*,*)'gtp3B line 1186: "',model(1:6),'" ',ch1
      phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHMQMQA)
      if(model(1:6).eq.'MQMQX ') then
! set also excess bit it will be tested below to create new structures
         phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHMQMQX)
      endif
      phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHLIQ)
! code below moved to rearrange_mqmqa
!      goto 888
! we must set correct fraction index in mqmqa_data%contyp(10,i)
! and also set %contyp(11,i) to %contyp(14,i) to sequential index in sublattice
! The order does not matter but same element should have same index
! mqmqa_data%contyp(10,i) set to order in fraction array
! constitlist is alphabetical (from sortin in enter_phase) but contyp is in
! TDB insertion order (from mqmqa_species). Reorder contyp to match constitlist
! so that downstream code (gtp3XQ etc.) can use the same index for both.
!
! 2026-05-11: Before the alignment, reorder constitlist into canonical
! (AA, AB, BB, ...) order based on the cation-pair splista indices stored in
! contyp(11,12).  Required because alphabetical ASCII sort on species names
! can put cross quads at the wrong slot (e.g., U/CL, U2/CL, UU2/CL where
! ASCII order yields AA, BB, AB and breaks the excess model).
      nclen=size(phlista(nyfas)%constitlist)
      do jk=1,nclen
         loksp=phlista(nyfas)%constitlist(jk)
         found_k=0
         do kkk=1,mqmqa_data%nconst
            if(abs(mqmqa_data%contyp(10,kkk)).eq.loksp) then
               found_k=kkk; exit
            endif
         enddo
         if(found_k.eq.0) then
            write(*,*)'3B MQMQA canonical sort: constitlist entry missing &
                 &in contyp:',jk,loksp
            gx%bmperr=4399; goto 1000
         endif
! Use the cation species' alphaindex (alphabetical position) instead of the
! raw splista index so the canonical (AA, AB, BB, ...) sort coincides with
! alphabetical species-name order in the normal single-valence case.  The
! raw splista index is TDB-declaration order and can put cation groups in
! arbitrary order when the elements are not declared alphabetically.
! Claude 2026.11.06: species in contyp(11..14) are the cation(s) followed
! by the anion(s).  contyp(1,q)=2 means a single cation (AA/XX or AA/XY),
! contyp(1,q)=1 two cations (AB/XX or AB/XY).  The anion pair is the
! outermost sort key so quads with the same anions stay together (the
! order assumed by ijklx).  With a single anion the order is unchanged.
         if(mqmqa_data%contyp(1,found_k).eq.2) then
            ncq=1
            can_a(jk)=splista(mqmqa_data%contyp(11,found_k))%alphaindex
            can_b(jk)=can_a(jk)
         else
            ncq=2
            can_a(jk)=min(splista(mqmqa_data%contyp(11,found_k))%alphaindex, &
                          splista(mqmqa_data%contyp(12,found_k))%alphaindex)
            can_b(jk)=max(splista(mqmqa_data%contyp(11,found_k))%alphaindex, &
                          splista(mqmqa_data%contyp(12,found_k))%alphaindex)
         endif
         can_c(jk)=splista(mqmqa_data%contyp(11+ncq,found_k))%alphaindex
         if(mqmqa_data%contyp(12+ncq,found_k).gt.0 .and. ncq+2.le.4) then
            can_d(jk)=splista(mqmqa_data%contyp(12+ncq,found_k))%alphaindex
            if(can_d(jk).lt.can_c(jk)) then
               s1=can_c(jk); can_c(jk)=can_d(jk); can_d(jk)=s1
            endif
         else
            can_d(jk)=can_c(jk)
         endif
         perm(jk)=jk
      enddo
! Bubble sort perm by (can_c, can_d, can_a, can_b) ascending
      do
         s1=0
         do jk=2,nclen
            if(can_c(perm(jk)).lt.can_c(perm(jk-1)) .or. &
               (can_c(perm(jk)).eq.can_c(perm(jk-1)) .and. &
                can_d(perm(jk)).lt.can_d(perm(jk-1))) .or. &
               (can_c(perm(jk)).eq.can_c(perm(jk-1)) .and. &
                can_d(perm(jk)).eq.can_d(perm(jk-1)) .and. &
                can_a(perm(jk)).lt.can_a(perm(jk-1))) .or. &
               (can_c(perm(jk)).eq.can_c(perm(jk-1)) .and. &
                can_d(perm(jk)).eq.can_d(perm(jk-1)) .and. &
                can_a(perm(jk)).eq.can_a(perm(jk-1)) .and. &
               can_b(perm(jk)).lt.can_b(perm(jk-1)))) then
               jj=perm(jk); perm(jk)=perm(jk-1); perm(jk-1)=jj
               s1=1
            endif
         enddo
         if(s1.eq.0) exit
      enddo
! Apply permutation to constitlist
      allocate(tmpcl(nclen))
      tmpcl=phlista(nyfas)%constitlist(1:nclen)
      do jk=1,nclen
         phlista(nyfas)%constitlist(jk)=tmpcl(perm(jk))
      enddo
      deallocate(tmpcl)
!
      do kkk=1,mqmqa_data%nconst
         kconlok(kkk)=0
         loksp=abs(mqmqa_data%contyp(10,kkk))
         do jk=1,size(phlista(nyfas)%constitlist)
            if(loksp.eq.phlista(nyfas)%constitlist(jk)) then
               kconlok(kkk)=jk
               exit
            endif
         enddo
         if(kconlok(kkk).eq.0) then
            write(*,*)'3B MQMQA: cannot map contyp entry to constitlist:',kkk
            gx%bmperr=4399; goto 1000
         endif
      enddo
      allocate(tmpcon(14,mqmqa_data%nconst))
      tmpcon=mqmqa_data%contyp(:,1:mqmqa_data%nconst)
      do kkk=1,mqmqa_data%nconst
         mqmqa_data%contyp(:,kconlok(kkk))=tmpcon(:,kkk)
      enddo
      deallocate(tmpcon)
! Move constoi, totstoi, pp (and con2sp if allocated) along with contyp so all
! per-quad arrays stay aligned in the new (constitlist) order.
      allocate(tmpsto(4,mqmqa_data%nconst))
      tmpsto=mqmqa_data%constoi(:,1:mqmqa_data%nconst)
      do kkk=1,mqmqa_data%nconst
         mqmqa_data%constoi(:,kconlok(kkk))=tmpsto(:,kkk)
      enddo
      deallocate(tmpsto)
      allocate(tmptot(mqmqa_data%nconst))
      tmptot=mqmqa_data%totstoi(1:mqmqa_data%nconst)
      do kkk=1,mqmqa_data%nconst
         mqmqa_data%totstoi(kconlok(kkk))=tmptot(kkk)
      enddo
      deallocate(tmptot)
      if(allocated(mqmqa_data%pp)) then
         allocate(tmppp(4,mqmqa_data%nconst))
         tmppp=mqmqa_data%pp(:,1:mqmqa_data%nconst)
         do kkk=1,mqmqa_data%nconst
            mqmqa_data%pp(:,kconlok(kkk))=tmppp(:,kkk)
         enddo
         deallocate(tmppp)
      endif
      if(allocated(mqmqa_data%con2sp)) then
         allocate(tmpc2s(size(mqmqa_data%con2sp,1),mqmqa_data%nconst))
         tmpc2s=mqmqa_data%con2sp(:,1:mqmqa_data%nconst)
         do kkk=1,mqmqa_data%nconst
            mqmqa_data%con2sp(:,kconlok(kkk))=tmpc2s(:,kkk)
         enddo
         deallocate(tmpc2s)
      endif
! Update pinq: was indexing old TDB positions, now must index new positions
      do s1=1,mqmqa_data%npair
         if(mqmqa_data%pinq(s1).gt.0) &
              mqmqa_data%pinq(s1)=kconlok(mqmqa_data%pinq(s1))
      enddo
! Re-number contyp(5) sequentially in the new (constitlist) order so the
! invariant "noofpair == contyp(5,s1) at each pair quad" holds for gtp3XQ.
! Then propagate the renumbering to cross-quad refs in contyp(6..9), and
! permute pinq and qfnnsnn (both keyed by old pair index).
      allocate(pmap(mqmqa_data%npair))
      pmap=0
      new_p=0
      do s1=1,mqmqa_data%nconst
         old_p=mqmqa_data%contyp(5,s1)
         if(old_p.gt.0) then
            new_p=new_p+1
            pmap(old_p)=new_p
            mqmqa_data%contyp(5,s1)=new_p
         endif
      enddo
      do s1=1,mqmqa_data%nconst
         if(mqmqa_data%contyp(5,s1).eq.0) then
            do jj=6,9
               old_p=mqmqa_data%contyp(jj,s1)
               if(old_p.gt.0 .and. old_p.le.mqmqa_data%npair) &
                    mqmqa_data%contyp(jj,s1)=pmap(old_p)
            enddo
         endif
      enddo
      allocate(tmppin(mqmqa_data%npair),tmpqfn(mqmqa_data%npair))
      tmppin=0; tmpqfn=0.0d0
      do old_p=1,mqmqa_data%npair
         if(pmap(old_p).gt.0) then
            tmppin(pmap(old_p))=mqmqa_data%pinq(old_p)
            tmpqfn(pmap(old_p))=mqmqa_data%qfnnsnn(old_p)
         endif
      enddo
      mqmqa_data%pinq(1:mqmqa_data%npair)=tmppin
      mqmqa_data%qfnnsnn(1:mqmqa_data%npair)=tmpqfn
      deallocate(pmap,tmppin,tmpqfn)
      ll=0
      mqm1=0; mqm2=0
      contyp1: do kkk=1,mqmqa_data%nconst
         loksp=abs(mqmqa_data%contyp(10,kkk))
!         write(*,*)'3B index: ',loksp
! mqmqa_data%contyp(10,kkk) already set here ....
         mqmqa_data%contyp(10,kkk)=kkk
         do jk=1,size(phlista(nyfas)%constitlist)
            if(loksp.eq.phlista(nyfas)%constitlist(jk)) then
! just skip this .... only check we have correct number of species ...
!               mqmqa_data%contyp(10,kkk)=jk
               ll=ll+1
            endif
         enddo
!         write(*,555)'todo ',kkk,(mqmqa_data%contyp(jk,kkk),jk=1,14),&
!              trim(splista(phlista(nyfas)%constitlist(kkk))%symbol)
         if(mqmqa_data%contyp(5,kkk).gt.0) then
! fix sublattice index for AA/XX constituents
            s1=1
            sub1: do while(mqm1(s1).gt.0 .and. &
                 mqm1(s1).ne.mqmqa_data%contyp(6,kkk))
               s1=s1+1
            enddo sub1
            mqm1(s1)=mqmqa_data%contyp(6,kkk)
! save original index in 13
            mqmqa_data%contyp(13,kkk)=mqmqa_data%contyp(11,kkk)
            mqmqa_data%contyp(11,kkk)=s1
            s1=1
            sub2: do while(mqm2(s1).gt.0 .and. &
                 mqm2(s1).ne.mqmqa_data%contyp(7,kkk))
               s1=s1+1
            enddo sub2
            mqm2(s1)=mqmqa_data%contyp(7,kkk)
! save original index in 14
            mqmqa_data%contyp(14,kkk)=mqmqa_data%contyp(12,kkk)
! set constituent in second sublattice as negative
            mqmqa_data%contyp(12,kkk)=-s1
!         else
! for all other quadrpoles these contain species index for bonds
!            mqmqa_data%contyp(11,kkk)=0
!            mqmqa_data%contyp(12,kkk)=0
         endif
!         write(*,555)'done ',kkk,(mqmqa_data%contyp(jk,kkk),jk=1,14)
555      format('3B mqmqa ',a,i2,4i3,2i4,3i3,i4,2x,4i3,1x,a)
      enddo contyp1
      if(ll.ne.size(phlista(nyfas)%constitlist)) then
         write(*,*)'3B MQMQA constituent fractions problems',ll,&
              size(phlista(nyfas)%constitlist)
         gx%bmperr=4399; goto 1000
      endif
! finally list constitents, first a heading
!      phrec=>phlista(nyfas)
!      write(*,2)
2     format('3B     1',15x,'5',11x,'10',10x,'constoi')
!
!      do s1=1,mqmqa_data%nconst
!         conname=splista(phrec%constitlist(mqmqa_data%contyp(10,s1)))%symbol
!  conname=splista(phlista(nyfas)%constitlist(mqmqa_data%contyp(10,s1)))%symbol
!         conname=mqmqa_data%contyp(10,s1)))%symbol
!         connames(s1)=conname
!         write(*,3)s1,(mqmqa_data%contyp(ll,s1),ll=1,14),&
!              (mqmqa_data%constoi(ll,s1),ll=1,4),&
!              trim(splista(phlista(nyfas)%constitlist(s1))%symbol)
3        format('3B mq:',i2,4i3,1x,i3,1x,4i2,1x,i3,1x,4i2,4F5.1,1x,a)
!      enddo
!888   continue
!      write(*,*)'3B mqmqa constituents OK: ',mqmqa_data%nconst
!      write(*,31)
31    format('3B Maybe fix cations with several valencies here, line 1285'/)
!--------------------- code originally in rearrange_mqmqa
! Replace species indices in SNN quadruplets by sublattice fraction order
!      do s1=1,mqmqa_data%nconst
!         write(*,34)'3B before: ',s1,(mqmqa_data%contyp(s2,s1),s2=1,14)
34       format(a,i2,1x,4i2,1x,i3,1x,4i3,1x,i3,1x,4i3,2x,a)
!      enddo
!
! BIG BUG IN THIS LOOP, NOT INITIATED WHEN QUADS ENTERED
!      
      do s1=1,mqmqa_data%nconst
!         write(*,3434)s1,(mqmqa_data%contyp(jk,s1),jk=1,14)
3434     format('3B contyp2: ',i3,': ',4i3,1x,i4,1x,4i3,1x,i3,1x,4i3)
         if(mqmqa_data%contyp(5,s1).eq.0) then
! type(gtp_mqmqa) declared in gtp3_dd2.F90
! this is a SNN quadruplet with 2 or 4 pair links in %contyp(6..9,s1)
! and species indices in %contyp(11..14,s1)
! replace the species index in 11..14 by sublattuce fraction index in
! %contyp(11..12,pair).  The original species indices in %contyp(13..14,pair)
! det galler att halla tungan ratt i mun ... (swedish saying)
! NOTE: indices in 2nd sublattice set as negative!!!
!            minus=1
            allsubsp: do s2=11,14
               s3=mqmqa_data%contyp(s2,s1)
! at index s2 in s2 replace species index s3 with sublattice index, if 0 done
               if(s3.le.0) exit allsubsp
! if second sublattice set minus=-1
!               if(mqmqa_data%contyp(s2-10,s1).lt.0) minus=-1
!               write(*,*)'3B replace ',s1,' species ',s3,' in position ',s2
               do s4=6,9
! loop all pairs, s4, connected to this SNN for sublattice index of s3
                  s8=mqmqa_data%contyp(s4,s1)
!                  write(*,'(a,3i3)')'3B looking in pair: ',s5
                  if(s8.eq.0) then
! failed to find species s3 in any pair
                     write(*,*)'3B Cannot find a sublattice index order!'
                     gx%bmperr=4399; goto 1000
                  endif
! s5 is now index of a AA/XX, the index of the pair in %contyp is in pinq(s8)
! and finally in %contyp(13..14,s5) are species indices
                  s5=mqmqa_data%pinq(s8)
!                  write(*,'(a,3i3)')'3B taking s5 from s8: ',s5
                  if(s3.eq.mqmqa_data%contyp(13,s5)) then
                     mqmqa_data%contyp(s2,s1)=mqmqa_data%contyp(11,s5)
!                     write(*,35)'3B sublattice 1 index ',&
!                          mqmqa_data%contyp(11,s4),' inserted in ',&
!                          mqmqa_data%contyp(s2,s1)
35                   format(a,i3,a,i3)
                     cycle allsubsp
                  elseif(s3.eq.mqmqa_data%contyp(14,s5)) then
                     mqmqa_data%contyp(s2,s1)=mqmqa_data%contyp(12,s5)
!                     write(*,35)'3B sublattice 2 index ',&
!                          mqmqa_data%contyp(12,s4),' inserted in ',&
!                          mqmqa_data%contyp(s2,s1)
                     cycle allsubsp
                  endif
               enddo
            enddo allsubsp
         endif
      enddo
!
! ******************************** initiating allinone here
!      write(*,69)btest(phlista(nyfas)%status1,PHMQMQA),&
!           btest(phlista(nyfas)%status1,PHMQMQX)
!69    format('gtp3B line 1319 ',2l2)
      if(btest(phlista(nyfas)%status1,PHMQMQX)) then
! creating excess structures for allinone for MQMQX here? 
!         write(*,*)'gtp3B line 1322  >>>>>>>> initiate allonone <<<<<<<<<<< '
!        knr(1) is number of constituents in first sublattice
!         write(*,66)nyfas,size(const(1)),phtype
!66       format('3B Calling create_asymmetry from enter_phase',2i5,2x,a)
!              
!         call create_asymmetry(nyfas,knr(1),const,phtype)
!         write(*,66)phtype,nyfas
66       format('3B calling create_asymmetry for mqmqa phase: ',a,i5)
         call create_asymmetry(nyfas,const,phtype)
!
! In this routine we create xquad with indices to constituents
! create ternary asymmetric records
! create the binary allinone and initiate varkappa etc.
!         
      endif
! ******************************** initiating done ... some listing?
!
!      write(*,*)'3B segmentation fault above ... suck'
!
!      do s1=1,mqmqa_data%nconst
!         s2=phlista(nyfas)%constitlist(mqmqa_data%contyp(10,s1))
!         conname=splista(s2)%symbol
!         write(*,34)'3B final: ',s1,(mqmqa_data%contyp(s2,s1),s2=1,14),&
!              conname
!      enddo
!      stop 'testing'
!============================= end of MQMQA constituents
   elseif(uniquac) then
      phlista(nyfas)%status1=ibclr(phlista(nyfas)%status1,PHID)
      phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHUNIQUAC)
      phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHLIQ)
   elseif(emodel.eq.4) then
! this is the CVM or QC model with LRO
! NOTE emodel 2 and 3 are treaded with different IFs above
      phlista(nyfas)%status1=ibclr(phlista(nyfas)%status1,PHID)
      phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHCVMCE)
      write(*,*)'3B PHCVMCE bit set'
   elseif(emodel.eq.5) then
      phlista(nyfas)%status1=ibclr(phlista(nyfas)%status1,PHID)
      phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHTISR)
      write(*,*)'3B PHTISR bit set'
   elseif(emodel.eq.6) then
      phlista(nyfas)%status1=ibclr(phlista(nyfas)%status1,PHID)
      phlista(nyfas)%status1=ibset(phlista(nyfas)%status1,PHSROT)
      write(*,*)'3B PHSROT bit set'
   endif
! nullify links
   nullify(phlista(nyfas)%additions)
   nullify(phlista(nyfas)%ordered)
   nullify(phlista(nyfas)%disordered)
! initiate phcs, the phase composition set counter for nyfas redundant ??
! (not for reference phase 0) 
!   if(nyfas.gt.0) phcs(nyfas)=1
   if(noofph.gt.0) then
! clear the nophase bit
      globaldata%status=ibclr(globaldata%status,GSNOPHASE)
!---------------------- new code to generate phase tuple array here
! NOTE nooftuples updated in alphaphorder ... for old times sake
!      write(*,*)'3B number of phases: ',noofph
      do ll=1,noofph
! this is index in phlista
!         phasetuple(ll)%phaseix=phases(ll)
         phasetuple(ll)%lokph=phases(ll)
         phasetuple(ll)%compset=1
! this is alphabetical index
         phasetuple(ll)%ixphase=ll
! this is link to higher tuple of same phase
         phasetuple(ll)%nextcs=0
! this is the link to phase tuple from the phase
         jl=phlista(phases(ll))%linktocs(1)
         firsteq%phase_varres(jl)%phtupx=ll
         phasetuple(ll)%lokvares=jl
      enddo
!---------------------- new code end
   endif
! almost always enter volume model1, nyfas is lokph, use alphabetical index
   if(nyfas.gt.0) then
      if(.not.(btest(phlista(nyfas)%status1,PHUNIQUAC) .or.&
           btest(phlista(nyfas)%status1,PHGAS))) then
!      write(*,*)'3B enter_phase adding volume model: ',trim(name),nyfas
         call add_addrecord(nyfas,' ',volmod1)
      endif
   endif
1000 continue
!   write(*,*)'3B leaving enter_phase'
   return
 END subroutine enter_phase

!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/

!\addtotable subroutine create_asymmetry
!\begin{verbatim}
! subroutine create_asymmetry(lokph,knr,const,phtype)
 subroutine create_asymmetry(lokph,const,phtype)
! creates the data structure for asymmetric excess for MQMQA phase
! called from enter_phase when the MQMQX phase is entered
! lokph phase location
! number of constituents is in mqmqa_data%nconst
! const: character array, constituent (species) names in sequential order
! phtype: character*1, specifies G for gas, L for liquid X for MQMQX
   implicit none
   integer lokph
   character phtype*(*)
!   type(phase_varres), pointer :: phres
!   integer, dimension(*) :: knr
   character, dimension(*) :: const*(*)
!\end{verbatim}
!   integer ncat,nan,nquad  these are global variables
   double precision x,y
   integer iva,jva,nva,ivb,ivc,s1,jj,some
   type(gtp_phase_varres), pointer :: phres
!
! BoS 2025.11.12: when we are here the mqmqa_data already initiated
! that is done in ?? , mqmqa_species, around line 7062
! for example mqmqa_data%nconst and  mqmqa_data%contyp
! but I do not want to fiddle with that routine
! The global variables nquad etc are redundant but kept for the moment
! because I have forgotten most of what I did in 2020-2021 
!
! This routine can probably be integrated in correlate_const_and_quads
!
!
   write(*,5)'first',mqmqa_data%nconst,mqmqa_data%ncon1,mqmqa_data%ncon2,&
        mqmqa_data%lcat,mqmqa_data%nquad,mqmqa_data%ncat,&
        mqmqa_data%nan,lokph
5  format('3B in create_asymmetry ',a,' check: ',4i4,2x,3i4,' phase:',i3)
! list all quads arranged in alphabetical order
!   write(*,55)'A: ',((trim(splista(phlista(lokph)%constitlist(s1))%symbol)),&
!        s1=1,mqmqa_data%nconst)
! these names collected separately, not ordered alphabetically
!   write(*,55)'B: ',(trim(mqmqa_data%quadlist(s1)),s1=1,mqmqa_data%nconst)
! at this place copy copy quadlist in alphabetical order
   do s1=1,mqmqa_data%nconst
      mqmqa_data%quadlist(s1)=splista(phlista(lokph)%constitlist(s1))%symbol
   enddo
!   write(*,55)'C: ',(trim(mqmqa_data%quadlist(s1)),s1=1,mqmqa_data%nconst)
55 format('3B Const ',a,20(a,1x))
! The idea here is to handle cations with several valences such as U. Fe etc
!
! Make sure these variables are set !!
!   write(*,*)'3B calling init_excess_asymm'
!
   mqmqa_data%nquad=mqmqa_data%nconst
   mqmqa_data%ncat=mqmqa_data%ncon1
   mqmqa_data%nan=mqmqa_data%ncon2
   mqmqa_data%lcat=mqmqa_data%ncat*(mqmqa_data%ncat+1)/2
! Claude 2026.10.21: max was 10, the limit is now maxquads=99 quads
! (13 cations with one anion) which is also checked in mqmqa_species
! Claude 2026.11.06: no longer a limit of 99 quads, warning removed
!   if(mqmqa_data%ncat.gt.13) then
!      write(*,6)mqmqa_data%ncat,13
!6     format('3B **** Warning, too many cations: ',i2,' code assume max ',i2)
!   endif
!
!   write(*,5)'second',mqmqa_data%nconst,mqmqa_data%ncon1,mqmqa_data%ncon2,&
!        mqmqa_data%lcat,mqmqa_data%nquad,mqmqa_data%ncat,&
!        mqmqa_data%nan
!   nquad=mqmqa_data%nconst
!   ncat=mqmqa_data%ncon1
!   nan=mqmqa_data%ncon2
!   lcat=ncat*(ncat+1)/2
!
!   write(*,*)'3B inside create_asymmetry calling correlate_const_and_quads'
! this subroutine is in gtp3XQ.F90
   some=lokph
   call correlate_const_and_quads(some)
   if(some.ne.lokph) then
      write(*,*)'3B lokph change inside correlate_const_and_quads',&
           some,lokph
   endif
!
! phlista is TYPE gtp_phaserecord
! we assume only one anion, WHICH? it is set in mqmqa_data%contyp
!   nquad=phlista(lokph)%nooffr(1); x=nquad+0.1; y=0.5*(sqrt(x**2+1.0d0)-1.0d0)
!   ncat=y; nan=1
!   write(*,10)trim(phlista(lokph)%name),phlista(lokph)%phletter,nquad,x,y,ncat
!10 format('Phase name: ',a,' letter: ',a,' no of const: ',i3,2(1pe12.4),i3)
! There are some data in the mqmqa_data record?
!   write(*,20)mqmqa_data%nconst,mqmqa_data%ncon1,mqmqa_data%ncon2,&
!        mqmqa_data%exlevel
!20 format('3B Some mqmqa_data record data: ',4i4)
!
! these global values are duplicates but may be useful
!
! we have to set mqmqa_data%exlevel to a nonzero value !!!!!!!!!!!

   mqmqa_data%exlevel=100

! The values above already set in mqmqa_species, copied here
!   write(*,25)mqmqa_data%nconst,nquad,ncat,nan
25 format('3B In create_asymmetry from TDB: ',5i3)
!
! double precision, allocatable ::qfnnsnn(:)
!   write(*,30)size(mqmqa_data%qfnnsnn),(mqmqa_data%qfnnsnn(iva),iva=1,ncat)
30 format('FNN/SNN: ',i3,10(1pe10.2))
!   write(*,*)'3B line 1449 some lines may be needed for ternary asymmetry'
! The code below needed to read TERNARY asymmetry data
! skip code below, done in 3XQ <<<<<<<<<< may be needed for TERNARY asymmetry
!   goto 500
!>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>> not used below
! We have to make sure the quads are arranged in cation order !!
! 1   2   3   4  ... n   | n+1  ...   2n-1 | 2n          | ...     | n(n+1)/2
! 1,1 1,2 1,3 1,4    1,n | 2,2 2,3 .. 2,n  | 3,3 3,4     | ...     | n,n
! we have the cations in mqmqa_data%contyp(1..4)
!   do iva=1,mqmqa_data%nconst
! 11-14 gives element indices but a single cation only once
!      write(*,40)iva,(mqmqa_data%contyp(jva,iva),jva=11,14)
!40    format('3B: Quad elements: ',i3,2x,4i3)
!   enddo
! create a cross reference to make element 1 part of the first n quads
!          and the other elements in order
! then element 2 part of the second n-1 quads
! then element 3 part of the third set of n-2 quads
! use ijklx to calculate the index of constituent in xquad
! these allocated (also) in gtp3XQ ....
!   allocate(mqmqa_data%con2quad(nquad))
!   allocate(mqmqa_data%quad2con(nquad))
! maybe quad2con is also needed ??
!   write(*,*)'3B Number of quads:',mqmqa_data%nquad
! Claude 2026.11.06: the excess model (compvar, tersys, Toop/Kohler) assumes
! a single anion.  With several anions only the reference energy and the
! configurational entropy are calculated (stage 1 of multi-anion MQMQA).
   if(mqmqa_data%nan.ge.2) then
      write(kou,520)mqmqa_data%ncat,mqmqa_data%nan
520   format('3B MQMQA with ',i2,' cations and ',i2,' anions, using',&
           ' the excess model for several anions')
! the single anion excess data (compvar, tersys) are not created, the
! excess parameters are calculated by mqmqa_excess2 in gtp3XQ.F90
      goto 1000
   endif
   do nva=1,mqmqa_data%nquad
      iva=mqmqa_data%contyp(11,nva)
      ivb=mqmqa_data%contyp(12,nva)
!      write(*,*)'contyp: ',nva,iva,ivb
! I have no longer any idea what %contyp(11 or 12 means ...
      if(ivb.gt.0) then
         ivc=ijklx(iva,ivb,1,1)
      else
         ivc=ijklx(iva,iva,1,1)
      endif
!      write(*,*)'contyp: ',nva,iva,ivb,ivc
!      mqmqa_data%con2quad(nva)=ivc
!      mqmqa_data%quad2con(ivc)=nva
   enddo
!   write(*,*)'3B called ijklx :',mqmqa_data%nquad
!
500 continue
!
!   write(*,510)mqmqa_data%ncat,mqmqa_data%nan
510 format('3B calls init_excess_asymm in gtp3XQ for Kohler symmetry',2i3/)
!   write(*,511)size(const),phtype
511 format('3B To set ternary asymmetry ',i3,' phtype: "',a,'"')
!   do jj=1,size(const)
!      write(*,512)const(jj)
!512 format('Constituent ',i2,': ',a)
!   enddo
!
! we need to identify cations and anions
! cations are Cl, F, ?
! This subroutine is in gtp3XQ.F90, it creates an asymmetry record for KOHLER!
!   call init_excess_asymm(lokph,ncat,nan)
!   write(*,*)'3B create_asymmetry calls gtp3XQ init_excess_asym for ',lokph
   call init_excess_asymm(lokph)
!
!   write(*,*)'3B Back from init_excess_asymm'
! we have to set phres, maybe not needed if tersys allocated?
!   write(*,*)'3B call init_symmetric_varkappa',allocated(tersys)
   call find_phres(lokph,phres)
!   call init_symmetric_varkappa(phres,.true.)
   call init_symmetric_varkappa(phres,.false.)
!   write(*,*)'3B Back from init_symmetric_varkappa'
!   
1000 continue
   return
 end subroutine create_asymmetry

!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/

!\addtotable subroutine find_phres
!\begin{verbatim}
 subroutine find_phres(lokph,phres)
! convert a phase location to pointer to phase_varres
! lokph is phase location
! pointer
   implicit none
   integer lokph
   type(gtp_phase_varres), pointer :: phres
!\end{verbatim}
   type(gtp_equilibrium_data), pointer :: ceq
   integer i
!
!   write(*,*)'3B in find_phres',lokph
   ceq=>firsteq
! this is stupid ... but a short cut
   i=1
! we loop back here from a few lines below
5  continue
      i=i+1
      if(i.gt.1000) stop 'find_phres failed'
! this is very clumsy, but I have no better way
      phres=>ceq%phase_varres(i)
      if(phres%phlink.ne.lokph) goto 5
1000 return
 end subroutine find_phres

!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/

!\addtotable subroutine enter_cvmtfs_phase
!\begin{verbatim}
 subroutine enter_cvmtfs_phase(name,nsl,knr,const)
! enter an CVMTFS phase, tetrahedron FCC with just SRO
! name phase name
! nsl sublattices, must be 1
! knr number of elements, constituents are generated here
! const array of element namees
   implicit none
   integer nsl,knr(*)
   character name*24,const(*)*24
!\end{verbatim}
   integer ia,ib,ic,id,nq,ne,nn,la,lb,lc,ld
   integer, allocatable :: lenel(:)
   character*24, allocatable :: conel(:)
   character prefix*4,sroname*24,srosp(4)*24
   double precision stoisp(4)
!
!   write(*,*)'3B creating CVMTFS constituents with ',knr(1),'  elements'
   if(nsl.ne.1) then
      write(*,*)'The CVMTFS phase has a single set of sites.'
      gx%bmperr=4399; goto 1000
   endif
   if(knr(1).le.1 .or. knr(1).gt.10) then
      write(*,*)'The CVMTFS phase has too few or too many elements',knr(1)
      gx%bmperr=4399; goto 1000
   endif
! save names of elements and check they exist!
   ne=knr(1)
   allocate(conel(ne))
   allocate(lenel(ne))
   do ia=1,ne
      call find_species_record_noabbr(const(ia),ib)
      if(gx%bmperr.ne.0) goto 1000
      conel(ia)=const(ia)
      lenel(ia)=len_trim(const(ia))
   enddo
! create all SRO constituents in a sungle set of sites
! Note duplictates with the different elements on different sites only once
! This means LRO cannot be modeled but reduces the number of constituents
! They must be in a fixed order   
   prefix='Q000'
   nn=0
   do ia=1,ne
! species Q001_AAAA and Q00x_BBBB and Q0xy_CCCC etc
      if(nn.gt.maxconst) then
         write(*,*)'3B overflow of SRO constituents',nn
         gx%bmperr=4399; goto 1000
      endif
      srosp(1)=conel(ia)
      la=lenel(ia)
      nn=nn+1
      call incnum(prefix)
      sroname=prefix//'_'//srosp(1)(1:la)//srosp(1)(1:la)//&
           srosp(1)(1:la)//srosp(1)(1:la)
      stoisp(1)=one
      call enter_species(sroname,1,srosp,stoisp)
      if(gx%bmperr.ne.0) goto 1100
      const(nn)=sroname
      do ib=ia+1,ne
! species Qxyz_AAAB, Qxyz_AABB, Qxyz_ABBB and Qxyz_BBBC etc
         srosp(2)=conel(ib)
         lb=lenel(ib)
! AAAB
         nn=nn+1
         call incnum(prefix)
         sroname=prefix//'_'//srosp(1)(1:la)//srosp(1)(1:la)//&
              srosp(1)(1:la)//srosp(2)(1:lb)
         stoisp(1)=0.75D0
         stoisp(2)=0.25D0
         call enter_species(sroname,2,srosp,stoisp)
         const(nn)=sroname
! AABB
         nn=nn+1
         call incnum(prefix)
         sroname=prefix//'_'//srosp(1)(1:la)//srosp(1)(1:la)//&
              srosp(2)(1:lb)//srosp(2)(1:lb)
         stoisp(1)=0.5D0
         stoisp(2)=0.5D0
         call enter_species(sroname,2,srosp,stoisp)
         const(nn)=sroname
! ABBB
         nn=nn+1
         call incnum(prefix)
         sroname=prefix//'_'//srosp(1)(1:la)//srosp(2)(1:lb)//&
              srosp(2)(1:lb)//srosp(2)(1:lb)
         stoisp(1)=0.25D0
         stoisp(2)=0.75D0
         call enter_species(sroname,2,srosp,stoisp)
         if(gx%bmperr.ne.0) goto 1100
         const(nn)=sroname
         do ic=ib+1,ne
! this only if 3 elements or more
! species Qxyz_AABC, Qxyz_ABBC, Qxyz_ABCC and Qxyz_BBBC etc
            srosp(3)=conel(ic)
            lc=lenel(ic)
! AABC
            nn=nn+1
            call incnum(prefix)
            sroname=prefix//'_'//srosp(1)(1:la)//srosp(1)(1:la)//&
              srosp(2)(1:lb)//srosp(3)(1:lc)
            stoisp(1)=0.5D0
            stoisp(2)=0.25D0
            stoisp(3)=0.25D0
            call enter_species(sroname,3,srosp,stoisp)
            const(nn)=sroname
! ABBC
            nn=nn+1
            call incnum(prefix)
            sroname=prefix//'_'//srosp(1)(1:la)//srosp(2)(1:lb)//&
                 srosp(2)(1:lb)//srosp(3)(1:lc)
            stoisp(1)=0.25D0
            stoisp(2)=0.5D0
            stoisp(3)=0.25D0
            call enter_species(sroname,3,srosp,stoisp)
            const(nn)=sroname
! ABCC
            nn=nn+1
            call incnum(prefix)
            sroname=prefix//'_'//srosp(1)(1:la)//srosp(2)(1:lb)//&
                 srosp(3)(1:lc)//srosp(3)(1:lc)
            stoisp(1)=0.25D0
            stoisp(2)=0.25D0
            stoisp(3)=0.5D0
            call enter_species(sroname,3,srosp,stoisp)
            if(gx%bmperr.ne.0) goto 1100
            const(nn)=sroname
            do id=ic+1,ne
! this only if 4 elements or more
               srosp(4)=conel(id)
               ld=lenel(id)
! ABCD
               nn=nn+1
               call incnum(prefix)
!               sroname=prefix//'_'//srosp(ia)(1:la)//srosp(ib)(1:lb)//&
!                    srosp(ic)(1:lc)//srosp(id)(1:ld)
               sroname=prefix//'_'//srosp(1)(1:la)//srosp(2)(1:lb)//&
                    srosp(3)(1:lc)//srosp(4)(1:ld)
               stoisp(1)=0.25D0
               stoisp(2)=0.25D0
               stoisp(3)=0.25D0
               stoisp(4)=0.25D0
               call enter_species(sroname,4,srosp,stoisp)
               if(gx%bmperr.ne.0) goto 1100
               const(nn)=sroname
            enddo
         enddo
      enddo
   enddo
   knr(1)=nn
!   write(*,*)'3B leaving enter_cvmtfs, constituents: ',knr(1)
! update the number of constituents and their names ...
1000 continue
   return
1100 continue
   write(*,1110)'3B error entering cvmtfs species ',nn,trim(sroname),&
        (trim(srosp(ia)),ia=1,4),stoisp
1110 format(a,i4,1x,a,': ',4(1x,a),4(1pe12.2))
   goto 1000
 end subroutine enter_cvmtfs_phase

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine sort_ionliqconst
!\begin{verbatim}
 subroutine sort_ionliqconst(lokph,mode,knr,kconlok,klok)
! sorts constituents in ionic liquid, both when entering phase
! and decoding parameter constituents
! order: 1st sublattice only cations
! 2nd: anions, VA, neutrals
! mode=0 at enter phase, wildcard ok in 1st sublattice if neiher anions nor Va
! mode=1 at enter parameter (wildcard allowed, i.e. some kconlok(i)=-1)
! some  parameters not allowed, L(ion,A+:B,C), must be L(ion,*:B,C), check!
   implicit none
   integer lokph,knr(*),kconlok(*),klok(*),mode
!\end{verbatim}
   integer nk,jl,jk,mm,kkk,ionva,byte
   integer, dimension(:), allocatable :: kalpha,iord,iva,anion
!
   allocate(kalpha(knr(1)+knr(2)))
   allocate(iord(knr(1)+knr(2)))
   allocate(iva(knr(1)+knr(2)))
   allocate(anion(knr(1)+knr(2)))
! check1: constituents in sublattice 1 must all have positive charge
!   if(mode.eq.1) then
!      write(*,17)'3B sl2: ',knr(1),knr(2),(kconlok(mm),mm=1,knr(1)+knr(2))
!17    format(a,2i3,2x,10i3)
!   endif
   do nk=1,knr(1)
      if(kconlok(nk).lt.0) then
! wildcard give index -99. If mode=0 more checks later
         kalpha(nk)=-99
      elseif(splista(kconlok(nk))%charge.le.zero) then
         write(*,*)'3B In ionic_liquid only cations on first sublattice'
         gx%bmperr=4260; goto 1000
      else
         kalpha(nk)=splista(kconlok(nk))%alphaindex
      endif
   enddo
!   write(*,69)'3B In 1: ',knr(1),(kconlok(mm),mm=1,knr(1))
   if(knr(1).gt.1) then
      call sortin(kalpha,knr(1),iord)
      if(buperr.ne.0) then
         gx%bmperr=buperr
         goto 1000
      endif
      if(mode.eq.0 .and. kalpha(1).lt.0) then
! when entering phase a single wildcard allowed in first sublattice
         write(*,*)'3B Illegal parameter with wildcard mixed with cations'
         gx%bmperr=4261; goto 1000
      endif
      do jl=1,knr(1)
         klok(jl)=kconlok(iord(jl))
      enddo
   else
      klok(1)=kconlok(1)
   endif
!   write(*,69)'3B 1st:  ',knr(1),(kalpha(mm),mm=1,knr(1))
! check2: constituents in sublattice 1 must be ANIONS, VA and NEUTRALS
! in that order
   kkk=knr(1)
   jl=0
   jk=0
   ionva=0
   do nk=1,knr(2)
      if(mode.eq.0 .and. kconlok(nk+kkk).lt.0) then
! when entering phase no wildcards allowed in second sublattice
         write(*,*)'3B You cannot enter phase with wildcard on 2nd sublattice'
         gx%bmperr=4262; goto 1000
      elseif(kconlok(nk+kkk).lt.0) then
! wildcard, treat as anion ?? DO NOT ALLOW, what stoichiometry??
         write(*,*)'3B Ionic_liq parameter with wildcard on 2nd sublat. illegal'
         gx%bmperr=4262; goto 1000
!         jk=jk+1
!         anion(jk)=nk
      elseif(splista(kconlok(nk+kkk))%charge.gt.zero) then
         write(*,*)'3B No cations allowed on second sublattice'
         gx%bmperr=4263; goto 1000
      elseif(btest(splista(kconlok(nk+kkk))%status,SPVA)) then
! this is the hypothetical vacancy
         ionva=nk
      elseif(splista(kconlok(nk+kkk))%charge.eq.zero) then
! neutral species allowed, use iva, must be sorted after all anions and Va
         jl=jl+1
         iva(jl)=nk
      else
! anion
         jk=jk+1
         anion(jk)=nk
      endif
   enddo
!   write(*,88)'3B at 1:  ',knr(2),(kconlok(knr(1)+mm),mm=1,knr(2))
88 format(a,i4,2x,20i3)
! There are jl neutrals and jk anions, if vacancies set it as jk+1
! if wildcard on first sublattice neither ainons nor Va allowed on 2nd
   if(klok(1).lt.0 .and. (jk.gt.0 .or. ionva.ne.0)) then
      write(*,*)'3B Only neutrals on second sublattice if wildcard on first'
      gx%bmperr=4264; goto 1000
   endif
   do nk=1,jk
      if(anion(nk).gt.nk) then
! shift the anion to position nk, kconlok must be updated
         if(ionva.eq.nk) then
            byte=kconlok(kkk+nk)
            kconlok(kkk+nk)=kconlok(kkk+anion(nk))
            ionva=anion(nk)
            kconlok(kkk+ionva)=byte
!            write(*,88)'3B byt 1: ',knr(2),(kconlok(knr(1)+mm),mm=1,knr(2))
         else
            do mm=1,jl
               if(iva(mm).eq.nk) exit
            enddo
            if(mm.gt.jl) stop 'big bug'
            byte=kconlok(kkk+nk)
            kconlok(kkk+nk)=kconlok(kkk+anion(nk))
            iva(mm)=anion(nk)
            kconlok(kkk+iva(mm))=byte
!            write(*,88)'3B byt 2: ',knr(2),(kconlok(knr(1)+mm),mm=1,knr(2))
         endif
         anion(nk)=nk
      endif
   enddo
!   write(*,88)'3B at 2:  ',knr(2),(kconlok(knr(1)+mm),mm=1,knr(2))
! now all ions should be in positions 1..jk.  Fix position of vacancy
! by moving neiutrals
   if(ionva.gt.jk+1) then
      byte=kconlok(kkk+jk+1)
      kconlok(kkk+jk+1)=kconlok(kkk+ionva)
      kconlok(kkk+ionva)=byte
      iva(ionva)=ionva
      ionva=jk+1
   endif
!   write(*,88)'3B at 3:  ',knr(2),(kconlok(knr(1)+mm),mm=1,knr(2))
!   write(*,69)'3B 2nda: ',jk,&
!        (splista(kconlok(kkk+anion(mm)))%alphaindex,mm=1,jk)
!   if(ionva.gt.0) &
!        write(*,69)'3B 2ndv: ',1,splista(kconlok(kkk+ionva))%alphaindex
!   write(*,69)'3B 2ndn: ',jl,&
!        (splista(kconlok(kkk+iva(mm)))%alphaindex,mm=1,jl)
69 format(a,i3,2x,10i3,i5,10i3)
   do mm=1,knr(2)
      if(kconlok(kkk+mm).lt.0) then
         kalpha(mm+kkk)=-99
      else
         kalpha(mm+kkk)=splista(kconlok(kkk+mm))%alphaindex
      endif
   enddo
   kkk=knr(1)+1
!   write(*,69)'3B 2ndx: ',knr(2),(kalpha(mm+kkk-1),mm=1,knr(2))
   if(jk.gt.1) then
!      write(*,69)'3B kalpha: ',jk,(kalpha(kkk+mm-1),mm=1,jk)
      call sortin(kalpha(kkk),jk,iord)
      if(buperr.ne.0) then
         gx%bmperr=buperr; goto 1000
      endif
!      write(*,69)'3B sort jk: ',jk,(iord(kkk+mm-1),mm=1,jk)
      do mm=1,jk
         klok(kkk+mm-1)=kconlok(kkk+iord(mm)-1)
      enddo
   elseif(jk.gt.0) then
      klok(kkk)=kconlok(kkk)
   endif
   kkk=kkk+jk
   if(ionva.gt.0) then
      klok(kkk)=kconlok(kkk)
      kkk=kkk+1
   endif
   if(jl.gt.1) then
      call sortin(kalpha(kkk),jl,iord)
      if(buperr.ne.0) then
         gx%bmperr=buperr; goto 1000
      endif
      do mm=1,jl
         klok(kkk+mm-1)=kconlok(kkk+iord(mm)-1)
      enddo
   elseif(jl.gt.0) then
      klok(kkk)=kconlok(kkk)
   endif
   if(mode.eq.1) then
! final check for parameters:
! if only neutrals on sublatice 2 no interaction allowed on sublattice 1
      if(jk.eq.0 .and. ionva.eq.0) then
         if(knr(1).gt.1) then
            write(*,*)'3B Illegal interaction parameter'
            gx%bmperr=4265; goto 1000
         else
! replace whatever constituent specified in sublattice 1 by wildcard
            klok(1)=-99
         endif
      endif
   endif
!   write(*,69)'3B al1: ',knr(1)+knr(2),&
!        (klok(mm),mm=1,knr(1)+knr(2))
!   write(*,69)'3B al2: ',knr(1)+knr(2),&
!        (splista(klok(mm))%alphaindex,mm=1,knr(1)+knr(2))
!----------------------------------------------------------
1000 continue
   return
 end subroutine sort_ionliqconst

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine enter_composition_set
!\begin{verbatim}
 subroutine enter_composition_set(iph,prefix,suffix,icsno)
! adds a composition set to a phase.
! iph: integer, phase index
! prefix: character*4, optional prefix to original phase name
! suffix: character*4, optional suffix to original phase name
! icsno: integer, returned composition set index (value 2-9)
! ceq: pointer, to current gtp_equilibrium_data
!
! BEWARE this must be done in all equilibria (also during parallel processes)
! There may still be problems with equilibria saved during STEP and MAP
!
   implicit none
   integer iph,icsno
   character*(*) prefix,suffix
!   TYPE(gtp_equilibrium_data), pointer :: ceq
!\end{verbatim}
! also update phasetuple array !! csfree,highcs
   TYPE(gtp_equilibrium_data), pointer :: ceq
   integer lokph,ncs,nsl,nkk,lokcs,lokcs1,nprop,lastcs,jl,nyttcs
   integer leq,nydis,tuple,nz,jz
   character*4 pfix,sfix
   integer iva(maxconst)
   TYPE(gtp_phase_varres), pointer :: peq,neq,ndeq
   logical once
!
!   write(*,*)'3B in enter_composition set',iph,phases(iph),nooftuples
   once=.TRUE.
   if(iph.le.0 .or. iph.gt.noofph) then
      gx%bmperr=4050; goto 1000
   endif
! not implemented 
   lokph=phases(iph)
   ncs=phlista(lokph)%noofcs
   if(ncs.gt.8) then
! max 9 composition sets
      gx%bmperr=4092; goto 1000
   endif
! Claude 2026.10.16: PHMQMQX phases can have composition sets, the
! constitution independent data are in mqbinary and mqmqa_data and the
! mqmqaf record is copied below
   ceq=>firsteq
   icsno=ncs+1

! test if mmy is correct in all existing compsets
! OK here
!   do jl=1,ncs
!      lokcs=phlista(lokph)%linktocs(jl)
!      write(*,7)lokcs,firsteq%phase_varres(lokcs)%mmyfr
7  format('3B mmy: ',i4,10(F6.2))
!   enddo
! collect some data needed
   nsl=phlista(lokph)%noofsubl
   nkk=phlista(lokph)%tnooffr
   lokcs=phlista(lokph)%linktocs(phlista(lokph)%noofcs)
   lokcs1=lokcs
   nprop=ceq%phase_varres(lokcs)%nprop
   lastcs=phlista(lokph)%linktocs(phlista(lokph)%noofcs)
! one must set the VA bit in the constituent status array
   ivaloop: do jl=1,nkk
      iva(jl)=ceq%phase_varres(lastcs)%constat(jl)
   enddo ivaloop
! check that prefix is empty or start with a letter
   if(biglet(prefix(1:1)).ne.' ' .and. &
        (biglet(prefix(1:1)).lt.'A' .or. biglet(prefix(1:1)).gt.'Z')) then
      write(kou,*)'Prefix of composition set must start with a letter'
      gx%bmperr=4167; goto 1000
   endif
   if(biglet(suffix(1:1)).ne.' ' .and. &
        (biglet(suffix(1:1)).lt.'A' .or. biglet(suffix(1:1)).gt.'Z')) then
      write(kou,*)'Suffix of composition set must start with a letter'
      gx%bmperr=4167; goto 1000
   endif
!------------------------------------------------------------------
! begin threadprotected code >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
! composition sets must be created in all equilibria
! note that indices to phase_varres same in all equilibria
! >>> beware not tested created composition sets with several equilibria 
! maybe this call can be replaced by a simple assignment????
! create_parrecord in GTP3G.F90 update csfree etc 
!   call create_parrecords(lokph,nyttcs,nsl,nkk,maxcalcprop,iva,ceq)
!   call create_parrecords(lokph,nyttcs,nsl,nkk,maxcalcprop,iva,firsteq)
   call create_parrecords(lokph,nyttcs,nsl,nkk,maxcalcprop,iva,firsteq)
   if(gx%bmperr.ne.0) goto 1000
!   write(*,*)'3B added composition set: ',nyttcs,csfree
! add new tuple at the end and save tuple index
   tuple=nooftuples+1
!   phasetuple(tuple)%phaseix=phases(iph)
   phasetuple(tuple)%lokph=phases(iph)
   phasetuple(tuple)%compset=icsno
! New variables in phase tuple!, phase index and phase_varrres
   phasetuple(tuple)%ixphase=iph
   phasetuple(tuple)%lokvares=nyttcs
! nextcs is the index of next phasetuple for same phase
   leq=iph
! why upper bound error??
   do while(leq.le.nooftuples .and. phasetuple(leq)%nextcs.gt.0)
      leq=phasetuple(leq)%nextcs
   enddo
!   write(*,56)'3B setting nextcs in tuple: ',iph,phases(iph),nyttcs,leq,tuple
!56 format(a,10i5)
   phasetuple(leq)%nextcs=tuple
   nooftuples=tuple
!   write(*,*)'3B Adding phase tuple: ',tuple,iph,phases(iph)
! save index of tuple in new phase_varres record
   firsteq%phase_varres(nyttcs)%phtupx=tuple
!   write(*,31)'3B Phase tuple: ',nyttcs,tuple,iph,icsno,phases(iph)
31 format(a,10i5)
!   firsteq%phase_varres(lastcs)%phtupx=tuple
!   peq=>eqlista(1)%phase_varres(lastcs)
   peq=>firsteq%phase_varres(lastcs)
! sum up number of constituents!!
   nz=phlista(lokph)%tnooffr
!   write(*,*)'3B check: ',phlista(lokph)%nooffr,size(peq%yfr)
!   write(*,*)'3B added compset: ',iph,icsno,noeq()
!-------------------------------------------------------------------
! loop for all equilibria
!   write(*,*)'3B allocate composition set in all equilibria',noeq()
   alleq: do leq=1,noeq()
! LOOP for all equilibria records to add this composition set to phase lokph
! lastcs is the previously last composition set, nyttcs is the new,
! same in all equilibria, also for firsteq (eqlista(1))!!
      neq=>eqlista(leq)%phase_varres(nyttcs)
!      write(*,19)'3B equil loop 1: ',leq,eqlista(leq)%eqno,lokph,icsno,&
!           phlista(lokph)%linktocs(icsno),nyttcs,tuple,neq%phlink
19    format(a,10i4)
! why is phlista updated here? It is outside the equilibrium record ...
!      phlista(lokph)%linktocs(icsno)=nyttcs
      neq%phlink=lokph
!      write(*,19)'3B equil loop 2: ',phlista(lokph)%linktocs(icsno),neq%phlink
! prefix and suffix, only letters and digits allowed but not checked ...
      pfix=prefix; sfix=suffix; call capson(pfix); call capson(sfix)
      neq%prefix=pfix
      neq%suffix=sfix
! tuple index
      neq%phtupx=tuple
! initiate the phstate as entered (value 0)
      neq%phstate=PHENTERED
! increment composition set counter when leq=1, phlista same in all equilibria
      if(leq.eq.1) then
         phlista(lokph)%linktocs(icsno)=nyttcs
         phlista(lokph)%noofcs=phlista(lokph)%noofcs+1
      endif
!      write(*,19)'3B add tupple: ',leq,nooftuples,tuple,neq%phtupx,icsno,&
!           nyttcs,phlista(lokph)%linktocs(icsno),&
!           firsteq%phase_varres(nyttcs)%phtupx
!      write(*,311)'3B sites: ',leq,iph,icsno,neq%sites
! sites, abnorm and amount formula units 
      if(.not.allocated(neq%sites)) then
!         write(*,*)'3B allocation 1: ',nsl
         allocate(neq%sites(nsl))
      endif
      neq%sites=peq%sites
      neq%abnorm=peq%abnorm
      neq%amfu=zero
! copy quasichemical bonds (if any)!!
      neq%qcbonds=peq%qcbonds
! Claude 2026.10.16: copy the MQMQA variables, the assignment allocates
! and copies all arrays in mqmqaf
      if(btest(phlista(lokph)%status1,PHMQMQX)) neq%mqmqaf=peq%mqmqaf
!      write(*,311)'3B amfu: ',leq,iph,icsno,neq%amfu,neq%abnorm,peq%abnorm
311   format(a,3i3,6(1pe12.4))
! NOTE: these allocations below because create_parrecords does not work ...
! fractions and related
! NOTE: peq%yfr in firsteq is allocated maxconst=1000 as it is done
! before any elements entered!!! nz set above!!
!      nz=size(peq%yfr)
!      write(*,*)'3B allocate yfr: ',allocated(neq%yfr),nz,&
!           btest(phlista(lokph)%status1,phmfs)
      if(.not.allocated(neq%yfr)) then
!         write(*,*)'3B ********** 2039 allocate and copy yfr: ',nyttcs,nz
         allocate(neq%yfr(nz))
         neq%yfr=peq%yfr
      endif
! mmyfr is allocated here ...
!      write(*,*)'3B enter_compset: ',allocated(peq%mmyfr)
      if(allocated(peq%mmyfr)) then
         if(.not.allocated(neq%mmyfr)) then
!            write(*,*)'3B allocation 3: ',nz
            allocate(neq%mmyfr(nz))
            neq%mmyfr=peq%mmyfr
         endif
      endif
      if(allocated(peq%dpqdy)) then
! for ionic liquid, emergency bugfix 2017/02/16 Bo+Karl
         if(.not.allocated(neq%dpqdy)) then
            jz=size(peq%dpqdy)
            allocate(neq%dpqdy(jz))
            neq%dpqdy=peq%dpqdy
            jz=size(peq%d2pqdvay)
            allocate(neq%d2pqdvay(jz))
            neq%d2pqdvay=peq%d2pqdvay
         endif
      endif
! end bugfix
      if(.not.allocated(neq%constat)) then
! important!! constat has identification of the vacancy constituent !!
!         write(*,*)'3B allocation 4: ',nz
         allocate(neq%constat(nz))
         neq%constat=peq%constat
      endif
! copy status word but clear some bits CSDEFCON means default constitution
      neq%status2=peq%status2
      neq%status2=ibclr(neq%status2,CSDEFCON)
! set duplicate bit for auto in all equilibria
      if(len(suffix).ge.4) then
         if(suffix.eq.'AUTO') then
!            write(*,*)'3B setting bit CSTEMPAR in ',leq,nyttcs
            neq%status2=ibset(neq%status2,CSTEMPAR)
         endif
      endif
!
      if(.not.allocated(neq%gval)) then
! result arrays should have been allocated in create_parrecords ...
! but I do not call create_parrecords !!
!         write(*,83)'3B gval: ',leq,lokph,nyttcs,nprop,nz
83       format(a,10i5)
         allocate(neq%gval(6,nprop))
         allocate(neq%dgval(3,nz,nprop))
         allocate(neq%d2gval(nz*(nz+1)/2,nprop))
         allocate(neq%listprop(nprop))
      endif
!------------------- add addg ...
      if(btest(neq%status2,CSADDG)) then
         if(.not.allocated(neq%addg)) then
!            write(*,*)'3B allocation 6: ',1
            allocate(neq%addg(1))
            neq%addg(1)=peq%addg(1)
         endif
      endif
!--------------------
!      write(*,88)'3B cs: ',nz,neq%status2,neq%constat
88    format(a,i2,2x,Z16,2x,10(1x,i3))
! if there is a disordered fraction set one must copy the fraction set record
! and add a new parrecords to this. lokcs1 is first composition set
! do not forget to increment novarres and highcs
      disordered: if(btest(phlista(lokph)%status1,phmfs)) then
! copy the old fraction set record to the new
!------------------------ does this work??? disfra has a lot of data
         neq%disfra=peq%disfra
!------------------------- yes it works!!
!         write(*,*)'3B disfra 1: ',peq%disfra%ndd,neq%disfra%ndd
!         write(*,*)'disfra 2: ',peq%disfra%dxidyj(2),neq%disfra%dxidyj(2)
!--------------------------------------
         nsl=peq%disfra%ndd
         nkk=peq%disfra%tnoofxfr
!         write(*,*)'3B Creating disordered fraction set 1',lokcs1,nyttcs,nkk
         do jl=1,nkk
            iva(jl)=ceq%phase_varres(lokcs1)%constat(jl)
         enddo
         if(leq.eq.1) then
! allocate a parrecord for DISORDERED FRACTION SET for first equilibrium.
! Then use the same index: nydis, for all other equilibria.
! Maybe this can be made by a simple assignement???? NO !!!
            call create_parrecords(lokph,nydis,nsl,nkk,maxcalcprop,iva,firsteq)
            if(gx%bmperr.ne.0) goto 1000
         elseif(once) then
            write(kou,*)'3B creates a composition set in all equilibria'
            once=.FALSE.
!            write(kou,170)trim(eqlista(leq)%eqname),leq,lokcs1,nydis
!170         format('3B New composition set in equilibrium ',a,i4,&
!                 ' with lokcs and nydis index: ',2i4)
! ??????????? but the disordered fraction set is empty??
         endif
!         write(*,*)'3B disordered phase_varres: ',leq,nydis,csfree
         ndeq=>eqlista(leq)%phase_varres(nydis)
         ndeq%phlink=lokph
         ndeq%prefix=' '
         ndeq%suffix=' '
! sites must be copied to disordered phase_varres
!         write(*,*)'3B dsites: ',size(neq%disfra%dsites),size(neq%sites)
         ndeq%disfra%dsites=peq%disfra%dsites
! some status bits must be set
         ndeq%status2=ibset(ndeq%status2,CSDFS)
         neq%status2=ibset(neq%status2,CSDLNK)
! set the link from ordered disfra record to the disordered phase_varres record
         neq%disfra%varreslink=nydis
! allocate disordered fractions!!
!         write(*,*)'3B allocate disordered yfr?',allocated(ndeq%yfr),nkk
         if(.not.allocated(ndeq%yfr)) then
            allocate(ndeq%yfr(nkk))
         endif
!         write(*,*)'3B allocated disordered yfr?',allocated(ndeq%yfr)
      endif disordered
   enddo alleq
! end threadprotected code <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<< dpqdy
!-------------------------------------------------
!   write(*,*)'3B Link from ordred ',lastcs,&
!        ' to disordered ',ceq%phase_varres(lastcs)%disfra%varreslink
!   next=ceq%phase_varres(lastcs)%next
!   write(*,*)'3B Link from ordred ',next,&
!        ' to disordered ',ceq%phase_varres(next)%disfra%varreslink
1000 continue
! test if mmy is correct in all existing compsets
! OK here also ...
!   do jl=1,icsno
!      lokcs=phlista(lokph)%linktocs(jl)
!      write(*,7)lokcs,firsteq%phase_varres(lokcs)%mmyfr
!   enddo
!   write(*,*)'3B value of csfree,highcs: ',csfree,highcs
   return
 end subroutine enter_composition_set

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine suspend_composition_set
!\begin{verbatim}
 subroutine suspend_composition_set(iph,parallel,ceq)
! the last composition set is suspended in all equilibria
!
! If parallel is TRUE then execution is not in parallel (threaded)
!
   implicit none
   integer iph
   logical parallel
   type(gtp_equilibrium_data), pointer :: ceq
!\end{verbatim} %+
   TYPE(gtp_phase_varres), pointer :: varres,disvarres
   integer ics,lokph,lokcs,ncs,nsl,nkk,lastcs,nprop,idisvarres,kcs,leq
   lokph=phases(iph)
   ncs=phlista(lokph)%noofcs
! cannot remove composition set 1 or a nonexisting one
   if(ncs.le.1) goto 1000
   lokcs=phlista(lokph)%linktocs(ncs)
!   write(*,*)'3B suspend compset ',parallel
   if(parallel) then
! we have to stop all threads to do anyting with other equilibria, to
! suspend composition sets in other threads, skip that just suspend the
! last composition set of iph in this equilibrium, ceq
!$      if(omp_get_num_threads().eq.1) then
!$         write(*,*)'3B suspend ',iph,ncs
!$         if(btest(ceq%phase_varres(lokcs)%status2,CSTEMPAR)) then
!$            ceq%phase_varres(lokcs)%phstate=PHSUS
!$         endif
!-$      else
!-$        write(*,*)' *** Cannot suspend_composition_set in parallel'
!$      endif
      goto 1000
   endif
! we have many equilibria but is not running parallel
! suspend last composition set of iph in all equilibria where it is not stable
   do leq=1,noeq()
!      write(*,*)'3B suspend ',iph,ncs,&
!           eqlista(leq)%phase_varres(lokcs)%phstate,&
!           btest(eqlista(leq)%phase_varres(lokcs)%status2,CSAUTO),&
!           btest(eqlista(leq)%phase_varres(lokcs)%status2,CSTEMPAR)
      if(btest(eqlista(leq)%phase_varres(lokcs)%status2,CSTEMPAR) .and. &
           eqlista(leq)%phase_varres(lokcs)%phstate.le.PHENTERED) then
         eqlista(leq)%phase_varres(lokcs)%phstate=PHSUS
      endif
   enddo
!      
1000 continue
 end subroutine suspend_composition_set

!/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\

!\addtotable subroutine suspend_unstable_sets
!\begin{verbatim}
 subroutine suspend_unstable_sets(mode,ceq)
! suspend extra composition sets that are not stable
   implicit none
   integer mode
   TYPE(gtp_equilibrium_data), pointer :: ceq
!\end{verbatim}
   integer lokph,ics,lokcs
!   loop for all phases
   phases: do lokph=1,noofph
      if(phlista(lokph)%noofcs.eq.1) cycle phases
      sets: do ics=2,phlista(lokph)%noofcs
! never change first composition set, even if not stable
         lokcs=phlista(lokph)%linktocs(ics)
         if(ceq%phase_varres(lokcs)%phstate.gt.0) cycle sets
         ceq%phase_varres(lokcs)%phstate=PHSUS
      enddo sets
   enddo phases
1000 continue
   return
 end subroutine suspend_unstable_sets

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine remove_composition_set
!\begin{verbatim} %-
 subroutine remove_composition_set(iph,force)
! subroutine delete_composition_set(iph,force)
! the last composition set of phase iph is deleted, update csfree and highcs
! SPURIOUS ERRORS OCCUR IN THIS SUBROUTINE
!
! >>>>>>>>>>>>>>>>>>>>>>>>>>>> NOTE <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<< !
! Not safe to remove composition sets when more than one equilibrium       !
! >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>><<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<< !
!
! If force is TRUE delete anyway ... very dangerous ...
!
   implicit none
!
! BEWARE must be for all equilibria but maybe not allowed when threaded
!
   integer iph,jl,tuple
   logical force
!\end{verbatim}
   TYPE(gtp_phase_varres), pointer :: varres,disvarres
   integer ics,lokph,lokcs,ncs,nsl,nkk,lastcs,nprop,idisvarres,kcs,leq
!
!   write(*,*)'3B In remove_compsets',iph,csfree,highcs
   if(iph.le.0 .or. iph.gt.noofph) then
      gx%bmperr=4050; goto 1000
   endif
   lokph=phases(iph)
   ncs=phlista(lokph)%noofcs
   if(ncs.eq.1) then
! cannot remove composition set 1 or a nonexisting one
      gx%bmperr=4093; goto 1000
   else
      ics=ncs
   endif
   if(btest(globaldata%status,GSNOREMCS)) then
      write(*,*)'3B Not allowed to delete composition sets'
      gx%bmperr=4211; goto 1000
   endif
!   write(*,*)'3B Delete highest composition set: ',iph,lokph,ics
   if(noeq().gt.1) then
! the deletion of composition sets when many equilibia not allowed until
! further testing
      write(*,*)' Warning, attempt to delete composition set',&
           ' with many equilibria ignored'
      goto 1000
      if(force) then
         write(*,*)' *** WARNING: deleting composition sets',&
              ' in many equilibria may cause errors'
      else
         write(*,*)'Attempt to delete composition sets when many equilibria'
         gx%bmperr=4211; goto 1000
      endif
   endif
!$   if(.TRUE.) then
!      write(*,*)'Deleting composition sets impossible when running parallel'
!       write(*,*)'This subroutine must be executed in sequential'
!$      goto 1000
!$   endif
! find the tuple for this phase+compset
!CCI
   tuple = 0
!CCI
   loop: do jl=1,nooftuples
!      write(*,*)'3B tuple compset: ',jl,ics,phasetuple(jl)%compset
!      if(phasetuple(jl)%phaseix.eq.lokph) then
      if(phasetuple(jl)%lokph.eq.lokph) then
         if(phasetuple(jl)%compset.eq.ics) then
            tuple=jl; exit loop
         endif
      endif
   enddo loop
!   write(*,*)'3B remove composition set: ',iph,ics,lokph,tuple
   if(tuple.le.0) then
!      write(*,*)'No such tuple!!'
      gx%bmperr=4252; goto 1000
   endif
! collect some data
   nsl=phlista(lokph)%noofsubl
   nkk=phlista(lokph)%tnooffr
   lokcs=phlista(lokph)%linktocs(ics)
   lastcs=lokcs
   nprop=firsteq%phase_varres(lokcs)%nprop
!   write(*,*)'3B Removing varres record: ',lastcs
!-------------------------------------
! begin threadprotected code to remove lastcs >>>>>>>>>>>>>>>>>>>
! delete compset ics, shift higher down (not necessary)
! deallocate data in lokcs and return records to free list
!-------------------------------------
! We must remove the composition set in all equilibria
! the index to phase_varres is the same in all equilibria!!!!
   alleq: do leq=1,noeq()
      varres=>eqlista(leq)%phase_varres(lastcs)
! there can be unallocated phase_varres records below lastcs
      if(.not.allocated(varres%sites)) cycle alleq
      deallocate(varres%constat)
      deallocate(varres%yfr)
      if(allocated(varres%mmyfr)) then
! this is not allways allocated, clear CSDEFCON bit also
         varres%status2=ibclr(varres%status2,CSDEFCON)
         deallocate(varres%mmyfr)
      endif
      deallocate(varres%sites)
! these may not be allocated ...
!      write(*,*)'3B delete varres dsitesdy: ',leq,lokcs,size(varres%dsitesdy)
!      if(size(varres%dsitesdy).gt.1) deallocate(varres%dsitesdy)
!      if(size(varres%d2sitesdy2).gt.1) deallocate(varres%d2sitesdy2)
      deallocate(varres%listprop)
      deallocate(varres%gval)
      deallocate(varres%dgval)
      deallocate(varres%d2gval)
! There is a disordered fraction record .... more to deallocate
      disordered: if(allocated(varres%disfra%y2x)) then
         deallocate(varres%disfra%dsites)
         deallocate(varres%disfra%nooffr)
         deallocate(varres%disfra%splink)
         deallocate(varres%disfra%y2x)
         deallocate(varres%disfra%dxidyj)
! now deallocate and release the phase_varres record with disordered fractions
         idisvarres=varres%disfra%varreslink
         disvarres=>eqlista(leq)%phase_varres(idisvarres)
!         write(*,*)'3B Deallocationg disordered varres record ',idisvarres
         deallocate(disvarres%constat)
         deallocate(disvarres%yfr)
         if(allocated(disvarres%mmyfr)) then
            disvarres%status2=ibclr(disvarres%status2,CSDEFCON)
            deallocate(disvarres%mmyfr)
         endif
         deallocate(disvarres%sites)
! these may not be allocated ...
!         write(*,*)'3B delete cs dsitesdy: ',leq,size(disvarres%dsitesdy)
!         if(size(disvarres%dsitesdy).gt.1) deallocate(disvarres%dsitesdy)
!         if(size(disvarres%d2sitesdy2).gt.1) deallocate(disvarres%d2sitesdy2)
         deallocate(disvarres%listprop)
         deallocate(disvarres%gval)
         deallocate(disvarres%dgval)
         deallocate(disvarres%d2gval)
! BOS 1401227: I do not think this is an error, just ignore ...
!         if(size(disvarres%disfra%dsites).gt.0) then
!            write(*,*)'ERROR, only one level of disordering allowed',leq,&
!                 size(disvarres%disfra%dsites)
!            stop
!         endif
      else
         idisvarres=0
      endif disordered
   enddo alleq
!   write(*,*)'3B Done all equilibrium records'
! decrement the composition set counter for this phase
! the phlista record is global, not part of the equilibria
   phlista(lokph)%noofcs=phlista(lokph)%noofcs-1
! link the released phase_varres record back to free list,
! maintained in firsteq only
   if(idisvarres.ne.0) then
! there was a disordered phase_varres record, link it into free list
!      write(*,*)'3B Free list 2: ',csfree,idisvarres
      firsteq%phase_varres(idisvarres)%nextfree=csfree
      csfree=idisvarres
! make used but released
      firsteq%phase_varres(idisvarres)%status2=&
           ibset(firsteq%phase_varres(idisvarres)%status2,CSDEL)
! UNFINISHED this is not correct ....
      idisvarres=newhighcs(.false.)
      if(idisvarres.eq.highcs) highcs=idisvarres-1
!      write(*,*)'3B removed varres: ',idisvarres,csfree,highcs
   endif
! link the free phase_varres into the free list
!vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv
! UNFINISHED: the free list for phase_varres is not updated correctly
! The use of csfree is DANGEROUS, there can be unallocated varres recored
! before the record indiceted by csfree
! and allocated after!!!
!   write(*,*)'3B Free list 1: ',csfree,lastcs
   firsteq%phase_varres(lastcs)%nextfree=csfree
   csfree=lastcs
! mark this record used but deleted
   firsteq%phase_varres(lastcs)%status2=&
        ibset(firsteq%phase_varres(lastcs)%status2,CSDEL)
! UNFINISHED this is not correct
   idisvarres=newhighcs(.false.)
   if(highcs.eq.lastcs) highcs=lastcs-1
!^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
! finally shift all composition sets in phlista(lokph)%linktocs
! if last deleted then ics>phlista(lokph)%noofcs
   do kcs=ics,phlista(lokph)%noofcs
      phlista(lokph)%linktocs(kcs)=phlista(lokph)%linktocs(kcs+1)
   enddo
! and zero the last pointer to composition set.
   phlista(lokph)%linktocs(phlista(lokph)%noofcs+1)=0
!
! cleaning up phasetuple
   jl=phasetuple(tuple)%ixphase
!   write(*,*)
!   write(*,*)'3B cleaning up phase tuple when removing tuple: ',tuple,jl
   if(phasetuple(tuple)%compset.eq.2) then
! if the removed phasetuple has compset index 2 then zero the link in
! the original phase tuple ...
!      write(*,*)'3B link to tuple for compset 2 set to zero: ',tuple
      phasetuple(jl)%nextcs=0
   else
      jl=phasetuple(jl)%nextcs
! zero the nextcs pointer in the phase tuple pointing to tuple
      eternity: do while(phasetuple(jl)%nextcs.ne.tuple)
         if(jl.eq.phasetuple(tuple)%nextcs) then
            exit eternity
         endif
         if(phasetuple(jl)%nextcs.eq.0) then
!            write(*,*)'3B No such tuple: ',phasetuple(tuple)%compset,tuple
            gx%bmperr=4252; goto 1000
         endif
         jl=phasetuple(jl)%nextcs
      enddo eternity
      phasetuple(jl)%nextcs=0
   endif
!
!>>>>>>>>>>>>>>>>> THINK <<<<<<<<<<<<<<<<<<<<<<<
!
! The assumption is that phase tuples are always ordered in increasing
! composition set number.  One will always delete the highest number.
! The main problem is to ensure that %nextcs is correct and that the
! nextcs from the first composition set is updated correctly, also when
! phase tuples from other phases are deleted.
!
!   write(*,*)'3B Free list 1: ',csfree,highcs,lokcs
! update phasetuple array, overwrite tuple.  This means tuples may change phase
! NOTE the first tuple for a phase+compset=1 will never change position.  Only
! those created later may be shifted ... but that may be complicated enough ...
!   write(*,*)'3B Shifting phase tuples above deleted: ',tuple,nooftuples
!   write(*,770)'3B1:',(jl,phasetuple(jl),jl=tuple-1,nooftuples)
770 format(a,3(6i4,';'),(/4x,6i4,';',6i4,';',6i4,';'))
! It is always the last compset of a phase that is removed,
! all nextcs links goes to higher tuples
   do jl=tuple+1,nooftuples
!      phasetuple(jl-1)%phaseix=phasetuple(jl)%phaseix
      phasetuple(jl-1)%lokph=phasetuple(jl)%lokph
      phasetuple(jl-1)%compset=phasetuple(jl)%compset
      phasetuple(jl-1)%ixphase=phasetuple(jl)%ixphase
      phasetuple(jl-1)%lokvares=phasetuple(jl)%lokvares
! all tuples have moved down one position ... thus nextcs decremented by one
      if(phasetuple(jl)%nextcs.gt.0) then
         phasetuple(jl-1)%nextcs=phasetuple(jl)%nextcs-1
      else
! unless it is zero in which case it keeps its value
         phasetuple(jl-1)%nextcs=0
      endif
! we must change the link to this tuple starting from ixphase ??
      if(phasetuple(jl-1)%compset.eq.2) then
!         write(*,*)'3B Changing link to compset 2: ',&
!              phasetuple(jl-1)%ixphase,jl-1
         phasetuple(phasetuple(jl-1)%ixphase)%nextcs=jl-1
      endif
!
! THERE IS SOME ERROR HERE ... macro Nestor-800 with 21 elements returned
! sometimes that a tuple did not exist.
!
! we must change the link in the phase_varres records also!!
!      lokph=phasetuple(jl-1)%phaseix
      lokph=phasetuple(jl-1)%lokph
      lokcs=phlista(lokph)%linktocs(phasetuple(jl-1)%compset)
      if(lokcs.le.0) then
         write(*,*)'3B index pf phase_varres <=0',jl-1,lokph
         gx%bmperr=4399; goto 1000
      endif
!      write(*,771)'3B Shifting down ',jl,nooftuples,phasetuple(jl-1)%phaseix,&
!           phasetuple(jl-1)%compset,lokph,lokcs
!771   format(a,10i5)
! in all equilibrium records, luckily the phase_varres record the same in all!!
      do leq=1,noeq()
         eqlista(leq)%phase_varres(lokcs)%phtupx=jl-1
      enddo
   enddo
!   write(*,770)'3B2:',(jl,phasetuple(jl),jl=tuple-1,nooftuples)
   nooftuples=nooftuples-1
! the last tuple must explicitly have its link set to zero ?? done
!   phasetuple(nooftuples)%nextcs=0
!      write(*,*)'3B Warning: phase tuples may have changed phase ...'
!   write(*,770)'3B 2: ',(phasetuple(jl),jl=tuple-4,nooftuples)
! end threadprotected code <<<<<<<<<<<<<<<<<<<<<<<<
!-------------------------
1000 continue
   return
 end subroutine remove_composition_set

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine suspend_somephases
!\begin{verbatim}
  subroutine suspend_somephases(mode,invph,dim1,dim2,ceq)
! This was added to handle calculating restricted equilibria during mapping
! to suspend (mode=1) or restore (mode=0) phases not involved
! in an invariant equilibrium.
! invph is array with phases that are involved, it has dimension (dim1,*)
! the current status is saved and restored 
    implicit none
    integer mode,dim1,dim2,invph(dim1,*)
    type(gtp_equilibrium_data), pointer :: ceq
!\end{verbatim}
    integer, save, allocatable, dimension(:) :: phtupixstatus
    integer, save :: ntup
    integer ii,jj,kk,lokcs,lokph
    character phname*24
    ii=nooftup()
    kk=0
    if(mode.eq.1) then
! after saving current status suspend all phases not included in invph
!       write(*,*)'3B suspending some phases',ii
       ntup=ii
       if(allocated(phtupixstatus)) then
          write(*,*)'3B calls to suspend_somephases cannot be nested'
          gx%bmperr=4399; goto 1000
       else
          allocate(phtupixstatus(ntup))
       endif
       loop1: do ii=1,ntup
          lokcs=phasetuple(ii)%lokvares
          phtupixstatus(ii)=ceq%phase_varres(lokcs)%phstate
          do jj=1,dim2
!             write(*,*)'3B suspend? ',jj,lokcs,&
!                  phlista(invph(1,jj))%linktocs(invph(2,jj)),phtupixstatus(ii)
! invph(1,jj) is index in phases (phase and alphabetcal order)
! lokph is the order the phase were entered into phlista (arbitrary)
             lokph=phases(invph(1,jj))
             if(lokcs.eq.phlista(lokph)%linktocs(invph(2,jj))) then
!                write(*,'(a,6i5)')'3B not suspending',jj,invph(1,jj),&
!                     invph(2,jj),phlista(lokph)%linktocs(invph(2,jj))
                cycle loop1
             endif
          enddo
! this phase should be suspended
          kk=kk+1
          ceq%phase_varres(lokcs)%phstate=PHSUS
       enddo loop1
!       write(*,'(a,i3,a,i3)')'3B suspededed ',kk,' phases out of ',ntup
    elseif(mode.eq.0) then
! restore status of all phases except those in invph
!       write(*,*)'3B restoring some phases',ii
       if(ii.ne.ntup) then
          write(*,*)'3B number of phases and compsets changed!',ntup,ii
          stop
       endif
       do ii=1,ntup
          ceq%phase_varres(phasetuple(ii)%lokvares)%phstate=phtupixstatus(ii)
       enddo
!       write(*,'(a,i3,a)')'3B restored phase status for ',ntup,' phases'
       deallocate(phtupixstatus)
    else
       write(*,*)'3B mode must be 0 or 1'
       gx%bmperr=4399
    endif
1000 continue
    return
  end subroutine suspend_somephases

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine delete_unstable_compsets
!\begin{verbatim}
  subroutine delete_unstable_compsets(lokph,ceq)
! This was added to explictly delete unstable composition sets with AUTO set
! Compsets will be shifted down if a stable compset is after an unstable
! See subroutine TOTO_AFTER in gtp3Y.F90
!
    implicit none
    integer lokph
    type(gtp_equilibrium_data), pointer :: ceq
!\end{verbatim}
    integer ii,iph,lokcs
    write(*,*)'3B delete unstable compsets for phase: ',&
         trim(phlista(lokph)%name),phlista(lokph)%noofcs
! the first composition sets cannot be deleted even if unstable
    do ii=phlista(lokph)%noofcs,2,-1
       lokcs=phlista(lokph)%linktocs(ii)
       write(*,100)ii,btest(ceq%phase_varres(lokcs)%status2,CSAUTO),&
            btest(ceq%phase_varres(lokcs)%status2,CSTEMPAR)
100    format('3A compset: ',i2,' bits: ',2l2)
    enddo
!    call remove_composition_set(iph,.FALSE.)
    write(*,*)'Not implemented yet'
1000 continue
    return
  end subroutine delete_unstable_compsets

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine enter_parameter
!\begin{verbatim}
 subroutine enter_parameter(lokph,typty,fractyp,nsl,endm,nint,lint,ideg,&
      lfun,refx)
! enter a parameter for a phase from database or interactivly
! enter_parameter_inter(activly) is in gtp3D for some unknown reason ...
! typty is the type of property, 1=G, 2=TC, ... , n*100+icon MQ&const#subl
!       for MQMQA it is parameter type and powers >1000 !!
! fractyp is fraction type, 1 is site fractions, 2 disordered fractions
! FRACTYPE no longer supported, has to be determined by sublattices...
! nsl is number of sublattices
! endm has one constituent index for each sublattice
! constituents in endm and lint should be ordered so endm has lowest
! (done by decode_constarr)
! nint is number of interacting constituents (can be zero)
! lint(1,..) is array of sublattice for interactions
! lint(2,..) is array of constituent indices for interactions
! ideg is degree
! lfun is link to function (integer index) if -1 used for listing
! refx is reference (text) ... maybe use this also for MQMQA excess??
! if this is a phase with permutations all interactions should be in
! the first or the first two identical sublattices (except interstitals)
! a value in endm can be negative to indicate wildcard
! for ionic liquid constituents must be sorted specially
   implicit none
   integer, dimension(*) :: endm
   character refx*(*)
   integer lokph,fractyp,typty,nsl,nint,ideg,lfun
   integer, dimension(2,*) :: lint
!\end{verbatim}
   character notext*20,funexp*1024
   integer iord(maxsubl),jord(2,maxsubl)
   integer again,kkk,ll,kk1,mint,kk,lokint,iz,it,kint,ib,jl,zz,highint,sem
   integer lj,i1,i2,i3,newint,ifri,lokcs,noperm,firstint,listfun,ii,iq,jq
   integer, dimension(24) :: intperm
   integer, dimension(:,:), allocatable :: elinks
   integer, dimension(:,:), allocatable :: intlinks
   type(gtp_endmember), pointer :: newem,endmemrec,lastem
   type(gtp_interaction), pointer :: intrec,lastint,newintrec,donotforget
   type(gtp_interaction), pointer :: linktohigh
!   type(gtp_interaction), allocatable, target :: newintrec
   type(gtp_property), pointer :: proprec,lastprop,savedproplink
   TYPE(gtp_fraction_set) :: disfra
   TYPE(gtp_phase_add), pointer :: addrec
   logical ionliq
!
   if(gx%bmperr.ne.0) then
      write(*,*)'3B Error ',gx%bmperr,' set calling enter_parameter, cleared!'
      gx%bmperr=0
   endif
   fractyp=1
!   write(*,*)'3B In enter_parameter ',typty,nint,ideg
   if(btest(phlista(lokph)%status1,PHMFS)) then
! for phases with diordered set the number of sublattices can vary ....
      if(nsl.ne.phlista(lokph)%noofsubl) fractyp=2
! fractyp=2 has been used to indicate disordered set, that has to be fixed
!      write(*,3)trim(phlista(lokph)%name),typty,nsl,nint,fractyp
!3     format('Disordered fraction set error for ',a,' value ',4i4/&
!           'Please correct or report to support')
!      gx%bmperr=4069; goto 1000
   endif
!   write(*,'(a,10i5)')'3B param: ',typty,fractyp,lokph,nsl,nint,lfun
! listfun used when calling this routine just to list a parameter
   listfun=0
   if(nsl.ne.phlista(lokph)%noofsubl) then
! check if the phase has a disordered fraction set
! nothing is associated until the forst parameter added!!!
!      write(*,7)trim(phlista(lokph)%name),nsl,&
!           btest(phlista(lokph)%status1,PHMFS)
7     format('3B Parameter for ',a,' with ',i2,' sublattices ',&
           'is part of disordered fraction set: ',l2)
      if(btest(phlista(lokph)%status1,PHMFS)) then
         goto 50
      else
         write(*,8)trim(phlista(lokph)%name),nsl
8        format('Parameter fo phase ',a,' has wrong number of sublattice ',i2)
!         gx%bmperr=4065; goto 1000
         gx%bmperr=4065; goto 2000
      endif
   endif
! this is for site fractions
!   write(*,6)'enter_parameter 1: ',lokph,nsl,phlista(lokph)%noofsubl,nint,ideg
6  format(a,10i5)
!   if(nsl.ne.phlista(lokph)%noofsubl) then
! parameter may belong to 
!      if(associated(phlista(lokph)%disordered)) goto 50
!      write(*,9)trim(phlista(lokph)%name),nsl,&
!           associated(phlista(lokph)%disordered)
!      gx%bmperr=4065; goto 1000
9     format('Wrong number of sublattices in parameter for ',a,i4,l3)
!   endif
   kkk=0
   jord=0
   sublloop: do ll=1,nsl
      emloop: do kk=1,phlista(lokph)%nooffr(ll)
         kk1=kkk+kk
!         write(*,12)lokph,nsl,ll,endm(ll),kk1,phlista(lokph)%constitlist(kk1)
!12       format('3B enter_parameter 2A: '4I4,5x,2i5)
         if(endm(ll).eq.phlista(lokph)%constitlist(kk1)) then
            iord(ll)=kk1
            goto 17
         endif
      enddo emloop
      if(endm(ll).eq.-99) then
! wildcard, sorted at the end
         iord(ll)=-99
      else
!         write(*,1211)trim(phlista(lokph)%name),ll
1211     format('3B error in enter_parameter ',a,i5)
!         gx%bmperr=4096; goto 1000
         gx%bmperr=4096; goto 2000
      endif
17     continue
      kkk=kkk+phlista(lokph)%nooffr(ll)
   enddo sublloop
!   write(*,13)'3B enter_parameter 2B: ',(iord(ll),ll=1,nsl)
13 format(a,10i4)
!  if(nint.eq.2) write(*,*)'enter_parameter 2C: ************************ '
! end member constituents found, check interaction
! interactions are in sublattice order in lint
!80  continue
   mint=1
23 continue
   kkk=0
   if(mint.le.nint) then
      do ll=1,nsl
         if(lint(1,mint).eq.ll) then
            intloop: do kk=1,phlista(lokph)%nooffr(ll)
               kkk=kkk+1
!              write(*,15)mint,lint(2,mint),kkk,phlista(lokph)%constitlist(kkk)
               if(lint(2,mint).eq.phlista(lokph)%constitlist(kkk)) then
! write(*,*)'enter_parameter jord: ',mint,ll,kkk
!                  write(*,*)'3B Int no, subl, const: ',mint,ll,kkk
                  jord(1,mint)=ll
                  jord(2,mint)=kkk
                  mint=mint+1
!  write(*,*)'3B enter_parameter mint1: ',mint,ll,kkk,nint
                  if(mint.gt.nint) goto 28
                  goto 23
               endif
            enddo intloop
! a constituent does not exist in sublattice ll
!    write(*,16)ll,mint,lint(1,mint),lint(2,mint)
!            gx%bmperr=4066; goto 1000
            gx%bmperr=4066; goto 2000
         endif
         kkk=kkk+phlista(lokph)%nooffr(ll)
      enddo
   endif
28  continue
! looking for bug entering ternary MQMQA parameter
!   if(mqenter) write(*,700)mint,nint
700 format('3B enter_parameter mint2: ',2i3)
15  format('enter_parameter x: ',4I4)
16  format('enter_parameter y: ',4I4)
   if(mint.lt.nint) then
!      write(*,*)'3B enter_param error: ',nint,mint,lint(1,mint),lint(2,mint)
      gx%bmperr=4067; goto 1000
   endif
!   write(*,33)'3B epar 1: ',nint,((lint(iq,jq),iq=1,2),jq=1,nint)
33 format(a,i3,' : ',3(2i4,3x))
   goto 90
!----------------
! code below is for disordered fraction types, use fractset record
! one could try to handle both fraction types in the same code but
! that would just make it very very messy
50  continue
   if(.not.btest(phlista(lokph)%status1,PHMFS)) then
! there are no disordered fraction sets for this phase
!      gx%bmperr=4068; goto 1000
      gx%bmperr=4068; goto 2000
   endif
!   write(*,*)'3B adding disordered parameter to ',trim(phlista(lokph)%name)
   lokcs=phlista(lokph)%linktocs(1)
   disfra=firsteq%phase_varres(lokcs)%disfra
! number of sublattices in the disordered set
!   write(*,*)'3B disordered ',nsl,disfra%ndd
   if(nsl.ne.disfra%ndd) then
!      gx%bmperr=4069; goto 1000
      gx%bmperr=4069; goto 2000
   endif
   kkk=0
!   write(*,*)'3B: disordered parameter: ',nsl
   do ll=1,nsl
      do kk=1,disfra%nooffr(ll)
         kk1=kkk+kk
!          write(*,12)ll,endm(ll),kk1,disfra%splink(kk1)
         if(endm(ll).eq.disfra%splink(kk1)) then
            iord(ll)=kk1
            goto 67
         endif
      enddo
      if(endm(ll).eq.-99) then
! wildcard
         iord(ll)=-99
      else
!         write(*,*)'3B in enter_parameter'
!         gx%bmperr=4051; goto 1000
         gx%bmperr=4051; goto 2000
      endif
67     continue
      kkk=kkk+disfra%nooffr(ll)
   enddo
! check interaction constituents
   mint=1
73  continue
   kkk=0
   if(mint.le.nint) then
      do ll=1,nsl
         if(lint(1,mint).eq.ll) then
            do kk=1,disfra%nooffr(ll)
               kkk=kkk+1
               if(lint(2,mint).eq.disfra%splink(kkk)) then
                  jord(1,mint)=ll
                  jord(2,mint)=kkk
!   write(*,75)mint,lint(1,mint),lint(2,mint),kkk,ll,jord(1,mint),jord(2,mint)
75 format('ep 75: ',8i4)
                  mint=mint+1
                  if(mint.gt.nint) goto 78
                  goto 73
               endif
            enddo
! a constituent does not exist in sublattice ll
!            gx%bmperr=4066; goto 1000
            gx%bmperr=4066; goto 2000
         endif
         kkk=kkk+disfra%nooffr(ll)
      enddo
   endif
78  continue
   if(mint.lt.nint) then
!      gx%bmperr=4067; goto 1000
      gx%bmperr=4067; goto 2000
   endif
!---------------------------------------------------
! we have found all constituents for the end member and interactions
! now look if there are parameter records, otherwise create them
! try to keep end member records in some order of constituents ...
90 continue
!   if(fractyp.eq.2) then
! looking for bug entering 4 sublattice interaction parammeters ...
! I do not understand why listing this
!   if(mqenter) write(*,116)'3B: endm & int: ',(iord(ii),ii=1,nsl),&
!        (jord(1,ii),jord(2,ii),ii=1,nint)
116 format(a,4i3,' : ',2i3,2x,2i3)
   nullify(lastem)
!---------------------------------------------
! check that interactions are in sublattice and alphabetical order!!
   again=0
   intcheck: do lokint=2,nint
      if(jord(1,lokint).lt.jord(1,lokint-1)) then
         corrsubl: do iz=1,2
            it=jord(iz,lokint)
            jord(iz,lokint)=jord(iz,lokint-1)
            jord(iz,lokint-1)=it
         enddo corrsubl
         again=1
      elseif(jord(1,lokint).eq.jord(1,lokint-1)) then
         if(jord(2,lokint).lt.jord(2,lokint-1)) then
            it=jord(2,lokint)
            jord(2,lokint)=jord(2,lokint-1)
            jord(2,lokint-1)=it
!            write(*,*)'3B interactions: ',jord(2,lokint),jord(2,lokint-1)
            again=1
         elseif(jord(2,lokint).eq.jord(2,lokint-1)) then
!            write(*,656)'3B Illegal with same interaction constituent twice',&
!                 phlista(lokph)%name
656         format(a/' phase: ',a)
!            gx%bmperr=4266; goto 1000
            gx%bmperr=4266; goto 2000
         endif
      endif
   enddo intcheck
!   write(*,*)'3B Again: ',again
   if(again.eq.1) goto 90
!---------------------------------------------
! Make sure the endmember has the alphabetically lowest constituent
! and that the interaction is not the same as the endmember
!   write(*,92)'3B endmembers 1: ',(iord(iq),iq=1,nsl)
92 format(a,10i4)
!   write(*,93)'3B interaction 1: ',(jord(1,iq),jord(2,iq),iq=1,nint)
93 format(a,5(i6,i4))
   placeibloop: do kint=1,nint
! ll is the sublattice with interaction
      ll=jord(1,kint)
      placeib: if(jord(2,kint).eq.iord(ll)) then
!         write(*,*)'pmod3B: Illegal with interaction with same constituent'
! subroutine enter_parameter(lokph,typty,fractyp,nsl,endm,nint,lint,ideg,&
!      lfun,refx)
!         write(*,97)lokph,typty,fractyp,nsl,(endm(zz),zz=1,nsl),&
!              ideg,nint,(lint(1,zz),lint(2,zz),zz=1,nint)
97       format('pmod3B: Illegal with interaction with same constituent:'/&
              3i3,i4,2x,15(i5))
!         gx%bmperr=4266; goto 1000
         gx%bmperr=4266; goto 2000
      elseif(jord(2,kint).lt.iord(ll)) then
! constituent in iord higher than that in jord, exchange jord and iord.  
         ib=iord(ll)
         iord(ll)=jord(2,kint)
         if(kint.eq.nint) then
! there are no more interactions, just put ib in the place of jord(2,kint)
            jord(2,kint)=ib
         else
! a bit problematic, we may have to shift constituents in jord
            moreint: do mint=kint+1,nint
               if(jord(1,mint).gt.ll) then
! next interaction in another sublattice, put ib in jord(2,mint-1)
                  jord(2,mint-1)=ib
               else
                  shiftint: if(ib.lt.jord(2,mint)) then
! next interaction is higher, put ib in jord(2,mint-1)
                     jord(2,mint-1)=ib
                  else
! interacting constituent is lower, we must shift constituents down in jord
! It can be done one at a time?? Example: user enter:
! L(fcc,D,E,C,A,B): iord(1)='D', jord(2,*)='A', 'B', 'C', 'E' (ordered above)
! kint=1 replaces iord(1)='A'; look for the place for 'D'; ninit=4
! loop mint=2 but 'D' is higher than 'B' so shift jord one step making
!    jord(2,*)='B', 'C', 'C', 'E'; 
! loop mint=3 but D is higher than 'C' so shift jord(2,*)='B', 'C', 'E', 'E'; 
! Now 'D' is lesser than 'E' so place it in jord(2,3):
! jord(2,*)='B', 'C', 'D', 'E'; 
                     jord(2,mint-1)=jord(2,mint)
                     if(mint.lt.nint .and. jord(1,mint+1).eq.ll) then
                        jord(2,mint)=jord(2,mint+1)
                     else
                        jord(2,mint)=ib
                     endif
                  endif shiftint
               endif
            enddo moreint
         endif
      endif placeib
   enddo placeibloop
!   write(*,92)'3B endmembers 2: ',(iord(iq),iq=1,nsl)
!   write(*,93)'3B interaction 2: ',(jord(1,iq),jord(2,iq),iq=1,nint)
!---------------------------------------------
! there may be permutations for ordered phases  ... implemented for fcc only
! probably  also for BCC ...
   intperm=0
   ftyp1: if(fractyp.eq.1) then
      if(btest(phlista(lokph)%status1,PHFORD)) then
! These permutations may require 2 interaction records created ...
         call fccpermuts(lokph,nsl,iord,noperm,elinks,nint,jord,&
              intperm,intlinks)
!         if(gx%bmperr.ne.0) goto 1000
         if(gx%bmperr.ne.0) goto 2000
! make sure iord is alphabtically ordered to find the correct parameter
! iord(*) and elinks(*,1) are constituent indices, not species indices
         do jl=1,nsl
            iord(jl)=elinks(jl,1)
         enddo
      elseif(btest(phlista(lokph)%status1,PHBORD)) then
         call bccpermuts(lokph,nsl,iord,noperm,elinks,nint,jord,&
              intperm,intlinks)
!         if(gx%bmperr.ne.0) goto 1000
         if(gx%bmperr.ne.0) goto 2000
! make sure iord is alphabtically ordered to find the correct parameter
! iord(*) and elinks(*,1) are constituent indices, not species indices
!         write(*,76)'3B iord   ',(iord(jl),jl=1,nsl)
!         write(*,76)'3B elinks ',(elinks(jl,1),jl=1,nsl)
76       format(a,9i4)
         do jl=1,nsl
            iord(jl)=elinks(jl,1)
         enddo
      else
         noperm=1
      endif
   else
! fraction type 2 has no permutations
      noperm=1
   endif ftyp1
! parameters for site fractions
   if(fractyp.eq.1) then
      endmemrec=>phlista(lokph)%ordered
   else
      endmemrec=>phlista(lokph)%disordered
   endif
!   write(*,91)'3B enter_param 90: ',fractyp,nsl,(iord(ii),ii=1,nsl)
91 format(a,i2,i3,10i4)
!---------------------------------------------
! find endmember record, maybe create
   ionliq=btest(phlista(lokph)%status1,PHIONLIQ)
   findem: do while(associated(endmemrec))
      if(.NOT.ionliq) then
         lika:do lj=1,nsl
! iord(lj) can be negative for wildcard.  Wildcard endmedmemers at the end
            i1=iord(lj)
            if(.not.allocated(endmemrec%fraclinks)) then
               write(*,*)'3B Phase data structure error'
!               gx%bmperr=4399; goto 1000
               gx%bmperr=4399; goto 2000
            endif
            i2=endmemrec%fraclinks(lj,1)
            if(i1.gt.0) then
               if(i2.lt.0 .or. i1.lt.i2) then
! The new end member record should be inserted before this record
                  goto 100
               elseif(i1.gt.i2) then
! continue searching for the end member or place to create it
                  lastem=>endmemrec
                  endmemrec=>endmemrec%nextem
                  cycle findem
               endif
! here i1<0
            elseif(i2.gt.0) then
! continue searching for the end member or place to create it
               lastem=>endmemrec
               endmemrec=>endmemrec%nextem
               cycle findem
            endif
! It is the same "wildcard" value if both i1 and i2 are negative
         enddo lika
      else
! for ionic liquids insert endmembers in order of second sublattice ...
! This is important as we want to calculate all parameters with anions
! before we come to vacancy and neutrals which should be multiplied with Q
         illika:do lj=nsl,1,-1
! iord(lj) can be negative for wildcard.  Wildcard endmedmemers at the end
            i1=iord(lj)
            i2=endmemrec%fraclinks(lj,1)
            if(i1.gt.0) then
               if(i2.lt.0 .or. i1.lt.i2) then
! The new end member record should be inserted before this record
                  goto 100
               elseif(i1.gt.i2) then
! continue searching for the end member or place to create it
                  lastem=>endmemrec
                  endmemrec=>endmemrec%nextem
                  cycle findem
               endif
! here i1<0
            elseif(i2.gt.0) then
! continue searching for the end member or place to create it
               lastem=>endmemrec
               endmemrec=>endmemrec%nextem
               cycle findem
            endif
! It is the same "wildcard" value if both i1 and i2 are negative
         enddo illika
      endif
!-------------------------------------------------
! found end member record with same constituents
      goto 200
   enddo findem
!
! if lfun=-1 we want to list the function and not create anything
   if(lfun.lt.0) goto 900
!
!---------------------------------------------
! create endmember record
100 continue
! we have not found any endmember record so we have to insert a record here
! lokem may be nonzero if we exited from findem loop to this label
! this subroutine is in gtp3G (why?)
! elinks is allocated in bccpermut or fccpermut.  If no permutation it is not
! allocated which may cause segentation faults
   if(noperm.gt.1) then
      if(.not.allocated(elinks)) then
         write(*,*)'3B permutations but no elinks!'
!         gx%bmperr=4399; goto 1000
         gx%bmperr=4399; goto 2000
      endif
   elseif(.not.allocated(elinks)) then
! allocate a dummy elinks to avoid segmentation fault compiling with -lefence
         allocate(elinks(1,1))
   endif
! Special for MQMQA, we must store index in mqmqa_data%contyp for the
! endmember !!  use %antalem, it is not used anywhere else
!   if(btest(phlista(lokph)%status1,PHMQMQA)) then
!      write(*,*)'3B creating endmember for MQMQA'
!      do i1=1,mqmqa_data%nconst
!         write(*,599)i1,(mqmqa_data%contyp(i2,i1),i2=1,14)
!599      format('3X contyp: ',i2,1x,4i2,1x,i3,1x,4i2,1x,i2,4i3)
!      enddo
!      write(*,*)'3B MQMQA index: ',iord(1)
!   endif
! this subroutine is in gtp3G.F90
   call create_endmember(lokph,newem,noperm,nsl,iord,elinks)
!   write(*,*)'3B created endmember, value of nsl: ',nsl,elinks(1)
!   if(gx%bmperr.ne.0) goto 1000
   if(gx%bmperr.ne.0) goto 2000
   if(btest(phlista(lokph)%status1,PHMQMQA)) then
      newem%antalem=iord(1)
!      write(*,*)'3B enter_par: created MQMQA endmember ',lokph,newem%antalem
   endif
!   if(gx%bmperr.ne.0) goto 1000
   if(gx%bmperr.ne.0) goto 2000
! insert link to new from last end member record, lastem.
   if(.not.associated(lastem)) then
      if(fractyp.eq.1) then
         phlista(lokph)%ordered=>newem
      else
         phlista(lokph)%disordered=>newem
      endif
   else
!      emlista(lastem)%next=new
      lastem%nextem=>newem
   endif
! insert link from new to next (if lokem=0 this record is the last)
   newem%nextem=>endmemrec
   endmemrec=>newem
!---------------------------------------------------
! Here we have found or created the endmember record
! look for or create interaction record, NO WILDCARDS IN INTERACTIONS
! Interacting elements should be in sublattice and alphabetical order!!
200 continue
!   write(*,*)'3B enter_parameter mint3: ',mint,nint
   nullify(linktohigh)
   lokint=0
!
! this indicates an MQMQA excess parameter
!   if(ideg.ge.1000) write(*,201)lokph,endmemrec%fraclinks(1,1),lfun
201 format(/'3B line 3187 adding MQMQA excess from: ',3i5)
!
      mqmq: if(btest(phlista(lokph)%status1,PHMQMQX)) then
! mark the phase is not ideal
         phlista(lokph)%status1=ibclr(phlista(lokph)%status1,PHID)
         if(nint.eq.0) exit mqmq
!
! only for excess parameters
!       write(*,*)'3B Enter MQMQA excess special routine',associated(endmemrec)
! MQMQX has a very special way of handling interactions do not mess with OC
         call enter_mqmqa_excess_param(lokph,endmemrec,typty,nint,jord,&
              ideg,lfun,refx)
! ignore the rest if this subroutine, 
         if(mqmqtdb) write(*,*)'3B Back from mqmqa_excess ',&
              associated(endmemrec%intpointer)
         goto 2000
      endif mqmq
!
! below is the excess for normal phases
!=============================================================
! most MQMQA specific below should be removed or commented away
!
   someint: if(nint.gt.0) then
! when there are interaction records the ideal bit must be cleared
      phlista(lokph)%status1=ibclr(phlista(lokph)%status1,PHID)
! to locate interaction record,
      nullify(lastint)
      mint=1
      intrec=>endmemrec%intpointer
! some excess parameters in wrong order for MQMQA, what is lint?
!      write(*,202)lokph,nsl,typty,ideg,nint,(lint(2,i3),i3=1,nint)
! fraclinks is fraction index of constituent of MQMQA endmember OUI!!!
      sem=endmemrec%fraclinks(1,1)
!      write(*,202)lokph,nsl,typty,ideg,nint,sem,(jord(2,i3),i3=1,nint)
202   format(/'3B excess parameters:',5i4,', endmem:',i3,' jord: ',10i4)
      if(.not.associated(intrec)) then
! no interaction record for this endmember, create one unless lfun=-1
! It seems this record is created but never used so it remains empty
! create_interaction routine is in gtp3G.F90
         if(lfun.eq.-1) goto 900
         if(intperm(1).gt.0) then
            if(.not.allocated(intlinks)) then
               write(*,*)'3B permutations but no intlinks!'
!               gx%bmperr=4399; goto 1000
               gx%bmperr=4399; goto 2000
            endif
         elseif(.not.allocated(intlinks)) then
! allocate a dummy intlinks to avoid segmentation fault compiling with -lefence
            allocate(intlinks(1,1))
         endif
! this subroutine is in gtp3G.F90
!         write(*,*)'3B calling create_interaction 1'
         call create_interaction(newintrec,mint,jord,intperm,intlinks)
!         if(gx%bmperr.ne.0) goto 1000
         if(gx%bmperr.ne.0) goto 2000
! clear phpalm as it is needed to handle FCC and BCC permutations
         phlista(lokph)%status1=ibclr(phlista(lokph)%status1,PHPALM)
         endmemrec%intpointer=>newintrec
         intrec=>newintrec
         lastint=>intrec
         newint=1
      else
! problem with MQMQA excess, ordering of ternary parameter not working
! If new excess constituent lower than current this must replace
! current
!        write(*,298)intrec%status,intrec%fraclink(1),sem,(jord(2,i3),i3=1,nint)
298      format('3B **** existing interaction: ',i3,5x,10i3)
         newint=0
         firstint=0
      endif
300   continue
!      write(*,303)'3B at 300A: ',lokph,newint,nint,mint,intrec%status,gx%bmperr
303   format(a,10i3)
!
! interaction records should be ordered according to the sublattice
! with the interaction.  For interaction with permutations use the 
! sublattice of the first permutation
! WE MUST store interactions in sublattice order and in constituent order
! highint eventually not used ...
      highint=0
      nullify(linktohigh)
      findint: do while(mint.le.nint)
!         write(*,307)'3B At findint: ',mint,nint,newint,highint,&
!              intrec%sublattice(1),intrec%fraclink(1),jord(1,mint),jord(2,mint)
307      format(a,4i4,2x,2i3,2x,2i3)
         if(intrec%sublattice(1).eq.jord(1,mint) .and. &
              intrec%fraclink(1).eq.jord(2,mint)) then
!            write(*,*)'3B interaction levels: ',mint,nint
! found an interaction with same constituent (maybe just created)
!            if(mint.eq.nint) then
! This was modified 251128 for MQMQA parameters. First change nint.ge.nint 
! created problems for ternary parameters with different degrees
!            if(mint.ge.nint) then
            if(nint.eq.mint) then
!               write(*,*)'3B same or higher interaction, level: ',nint,mint
               nullify(linktohigh)
               goto 400
            elseif(nint.gt.mint) then
               if(btest(phlista(lokph)%status1,PHMQMQX)) then
! special for the crazy excess parameters in MQMQA
!                  write(*,*)'3B for MQMQA ceazy excess? '
! The MQMQA parameters does not use the degree for identical constitutions
                  goto 310
               endif
! for ternary composition dependent excess parameters just continue ...
!               write(*,*)'3B what to do when nint>mint? ',mint,nint
            endif
            lastint=>intrec
            linktohigh=>intrec
            intrec=>intrec%highlink
!            write(*,*)'3B linktohigh: ',linktohigh%sublattice(1),&
!                 linktohigh%fraclink(1)
! BUG!! This creates problem entering L(liquid,c,cr,v;0/1/2)
!            highint=1
! BUG !! but it is necessary to create 24 SRO parameter for 4 sublattice FCC
            mint=mint+1
            newint=1
            if(.not.associated(intrec)) then
!               write(*,*)'3B exit findint here'
               exit findint
            endif
         else
! nint is parameter interaction level, mint is ?
! Problems here when entering 24 reciprocal parameter for SRO in FCC
            if(mint.eq.nint) then
! error when storing permutations because newint=0 below.  Moved it to the end
! but that gave error L(liq,C,Cr,V) was stored as L(Liq,C,Cr,Fe,V)
! Add a check on mint, if mint=nint one cannot store it as higher
               newint=0
            endif
! we must store interactions in sublattice order and in order of constituent
! in jord(2,mint) otherwise we will never be able to find a permutation. 
            if(intrec%sublattice(1).gt.jord(1,mint)) then
               write(*,*)'3B insering interaction before existing',&
                    associated(linktohigh)
               exit findint
            endif
            nullify(linktohigh)
            lastint=>intrec
            intrec=>intrec%nextlink
!            write(*,*)'3B exit? ',associated(intrec),associated(linktohigh)
            if(.not.associated(intrec)) exit findint
            firstint=1
! more records on this interaction level ?
! this worked for permutations but gave other errors, see above
!            newint=0
         endif
      enddo findint
! we can be here either because mint>nint or no more interaction records
! we must create at least one interactionrecord, newint=0 if same level
! If intrec is associated the nextint link should be set to this
310    continue
!      write(*,*)'3B At 310',mint,nint,newint,highint,associated(intrec)
      if(mint.le.nint) then
! if lfun=-1 and parameter does not exist just skip away
         if(lfun.eq.-1) goto 900
!         write(*,303)'3B create at 310:',mint,nint,newint,firstint,highint,&
!              jord(1,mint),jord(2,mint)
         if(intperm(1).gt.0) then
            if(.not.allocated(intlinks)) then
               write(*,*)'3B permutations but no intlinks!'
!               gx%bmperr=4399; goto 1000
               gx%bmperr=4399; goto 2000
            endif
         elseif(.not.allocated(intlinks)) then
! allocate a dummy intlinks to avoid segmentation fault compiling with -lefence
            allocate(intlinks(1,1))
         endif
!         write(*,*)'3B calling create_interaction in gtp3G'
         call create_interaction(newintrec,mint,jord,intperm,intlinks)
!         if(gx%bmperr.ne.0) goto 1000
         if(gx%bmperr.ne.0) goto 2000
!         write(*,312)intperm(1),mint,jord(2,mint)
312      format('3B created expty interaction for',3i3)              
! clear PHPALM as calling palmtree is needed to handle FCC and BCC permutations
         phlista(lokph)%status1=ibclr(phlista(lokph)%status1,PHPALM)
         if(newint.eq.1) then
!           write(*,*)'3B Linking as higher',mint,highint,associated(linktohigh)
! We may have a high link already! Set it as nextlink!
!            write(*,*)'3B Using lastint'
            donotforget=>lastint%highlink
            lastint%highlink=>newintrec
            newintrec%nextlink=>donotforget
         elseif(associated(linktohigh)) then
!            write(*,*)'3B Using linktohigh'
!          write(*,*)'3B low: ',linktohigh%sublattice(1),linktohigh%fraclink(1)
!            write(*,*)'3B low: ',newintrec%sublattice(1),newintrec%fraclink(1)
            donotforget=>linktohigh%highlink
!            write(*,*)'3B low: ',donotforget%sublattice(1),&
!                 donotforget%fraclink(1)
            linktohigh%highlink=>newintrec
            newintrec%nextlink=>donotforget
            nullify(linktohigh)
         elseif(associated(intrec)) then
!            write(*,*)'3B Linking as previous',mint,highint
            newintrec%nextlink=>intrec
!            write(*,*)'3B Ho ho said the sixth'
            if(associated(lastint)) then
               lastint%nextlink=>newintrec
            else
! this should be linked from the endmember or lower order interaction
!               write(*,*)'3B No previous interaction on this level'
               endmemrec%intpointer=>newintrec
            endif
!            write(*,*)'3B Ha ha said the seventh'
         else
!            write(*,*)'3B Linking as next',mint
            lastint%nextlink=>newintrec
         endif
! redundant as newint set to 1 below ...
!         newint=0
         intrec=>newintrec
         lastint=>intrec
         mint=mint+1
! there may be more interaction records .... but they must all be created
!         write(*,*)'gtp3B maybe create more records ...',associated(linktohigh)
         newint=1
         goto 310
      endif
! Now we should have found or created the interaction record,
! We may have found the record it should be linked from if nint>mint
! check property list
400   continue
!      if(nint.gt.mint) then
! this has higher interaction than current, take %next link.
!         write(*,403)sem,(jord(2,ii),ii=1,nont)
!403      format('3B looking place of excess:',6i3)
!         intrec=>intrec%nextlink
!      endif
      proprec=>intrec%propointer
      if(.not.associated(proprec)) then
! do not create anything if lfun=-1
         if(lfun.eq.-1) goto 900 
         if(ideg.gt.9) then
            typty=ideg; ideg=0
!            write(*,*)'3B create excess proprec for MQMQA 1: ',typty,ideg,lfun
         endif
!         write(*,*)'3B create_proprec 1:',typty,ideg,lfun
! create_proprec is in gtp3G.F90
         call create_proprec(intrec%propointer,typty,ideg,lfun,refx)
!         if(gx%bmperr.ne.0) goto 1000
         if(gx%bmperr.ne.0) goto 2000
! if this is an MQMQA parameter some information in intrec%propinter%asymdata
! must be added here.  typty is 34, 35 or 36
         if(typty.ge.34 .and. typty.le.36) then
! sem is fraclink of endmember constiuent
            call create_mqmqa_excessprop(intrec%propointer%asymdata,&
                 sem,nint,jord)
         endif
      else
!         write(*,*)'3B create additional proprecord for same constituents!'
         goto 800
      endif
!     write(*,*)'3B enter_parameter 17: ',lokint,lokem,link
   else
! Found endmember and there is no interaction
! search the property list, there may not be the correct property!
      proprec=>endmemrec%propointer
      if(.not.associated(proprec)) then
! if no property record and lfun=-1 just list parameter equal to zero
! in MQMQA some endmembers have no Gibbs energy of formation!!!
         if(lfun.lt.0) goto 900
         if(ideg.gt.9) then
            typty=ideg; ideg=0
!            write(*,*)'3B create excess proprec for MQMQA 2: ',typty,ideg,lfun
         endif
!         write(*,*)'3B create_proprec 2: ',typty,ideg,lfun
         call create_proprec(endmemrec%propointer,typty,ideg,lfun,refx)
!         if(gx%bmperr.ne.0) goto 1000
         if(gx%bmperr.ne.0) goto 2000
      else
         goto 800
      endif
   endif someint
! all not done !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   goto 1000
!--------------------------------------------------------
! we found correct parameter record WITH A PROPERTY, now search property list
! This loop both for endmembers and interactions
800 continue
   do while(associated(proprec))
      lastprop=>proprec
! Claude 2026.10.15: MQMQA endmember parameters treated as other phases,
! before a second property record was added and the two values summed
!      if(btest(phlista(lokph)%status1,PHMQMQX)) then
!         if(proprec%proptype.eq.typty) then
!            write(*,803)proprec%proptype,typty
!803         format('3B adding one more property',2i5)
!         endif
!      elseif(proprec%proptype.eq.typty) then
      if(proprec%proptype.eq.typty) then
! With MQMQA one cannot change the expression of a property
! found property record, one should delete old and insert new function
! one must alse change the reference !!! And add the reference if new.
! mode=0 means no change of reference text if reference already exists
         call capson(refx)
         notext='*** Not set by user'
         call tdbrefs(refx,notext,0,ifri)
!         write(*,*)'3B value of ideg: ',ideg,proprec%degree
         if(ideg.le.proprec%degree) then
            if(lfun.eq.-1) then
               listfun=proprec%degreelink(ideg)
            elseif(proprec%degreelink(ideg).gt.0 .and. .not.amendparameter) then
! Claude 2026.10.15: the parameter exists, use AMEND PARAMETER to change it
               gx%bmperr=4376; goto 2000
            else
               proprec%degreelink(ideg)=lfun
               proprec%reference=refx
            endif
         elseif(lfun.ge.0) then
            call extend_proprec(proprec,ideg,lfun)
            proprec%reference=refx
         endif
         if(lfun.eq.-1) goto 900
         goto 1000
      endif
      proprec=>proprec%nextpr
   enddo
! if lfun=-1 we just want to list a the parameter which is zero
   if(lfun.lt.0) goto 900
! no record for this property at present, add a new property record
   if(ideg.gt.9) then
! this is probably an MQMQA parameter
      typty=ideg; ideg=0
!     write(*,*)'3B create excess proprec for MQMQA 3: ',typty,ideg,lfun
   endif
!
! ----------------------------------------------------------------------
!
!   write(*,*)'3B create_proprec 3:',typty,ideg,lfun
! lastprop%nextpr will be allocated insde create_proprec
   savedproplink=>lastprop
   call create_proprec(lastprop%nextpr,typty,ideg,lfun,refx)
!   if(gx%bmperr.ne.0) goto 1000
   if(gx%bmperr.ne.0) goto 2000
! In create_proprec the lastprop%nextpr has been allocated
!
! lastprop=>proprec
!
!   if(associated(savedproplink,lastprop)) then
!      write(*,*)'3B complicated'
!   else
!      write(*,*)'3B new record created'
!   endif
!   intrec%propointer=>savedproplink%nextpr
!   if(.not.associated(intrec%propointer)) then
!      write(*,*)'3B fundamental illusion lost'
!      stop 100
!   endif
! ----------------------------------------------------------------------
!
! Special for a second MQMQA parameter with same constituents ....
! must be added here.  typty is 34, 35 or 36
   if(typty.ge.34 .and. typty.le.36) then
! sem is fraclink of endmember constiuent
      call create_mqmqa_excessprop(intrec%propointer%asymdata,&
           sem,nint,jord)
      if(gx%bmperr.ne.0) then
         write(*,*)'3B error creating a next MQMQA excess parameter'
         goto 2000
      endif
   endif
! all done and go home ........ not quite ..........
   goto 1000
!--------------------------------------------------------
! this is for listing parameter
900 continue
   write(*,*)'3B list parameter ',lfun,listfun
   if(listfun.gt.0) then
      call list_tpfun(listfun,0,funexp)
! for the moment use the TPFUN symbol ...
      call wrice2(kou,0,12,78,1,funexp)
   else
      write(kou,*)'Parameter is zero'
   endif
!----------------------------------------------------------
1000 continue
   lastcheck: if(gx%bmperr.eq.0) then
! mark that the phase has at least one parameter
      phlista(lokph)%status1=ibset(phlista(lokph)%status1,PHHASP)
! if typty not equal 1 check there is an appropriate addition
! skip also typty<=0 .... although that should have created an error ...
      if(typty.le.1) exit lastcheck
!      write(*,*)'3B found parameter id: ',typty
      if(typty.gt.100) then
! typty>100 means property for a component, remove lower two digits
         i1=typty/100; zz=i1*100
      else
         zz=typty
      endif
!      write(*,*)'3B searching addition for parameter type: ',zz,typty
      addrec=>phlista(lokph)%additions
      addloop: do while(associated(addrec))
         checkprop: if(allocated(addrec%need_property)) then
            do i1=1,size(addrec%need_property)
               if(addrec%need_property(i1).eq.zz) then
! set the bit that this addition has at least one parameter 
!                write(*,*)'3B Found addition: ',trim(additioname(addrec%type))
                  addrec%status=ibset(addrec%status,ADDHAVEPAR)
                  goto 1005
               endif
            enddo
         endif checkprop
         addrec=>addrec%nextadd
      enddo addloop
! propid is an array initiated in gtp3A.F90, zz>100 means component unique
! VERY SPECIAL typty=26ij, zz=26 means UNIQUAC parameter, has no addition!!
      if(zz.gt.100 .and. i1.eq.26) then
         if(propid(i1)%symbol.ne.'UQT ') then
            write(*,*)'3B *** WARNING model parameter identifers confused!'
            stop
         endif
      endif
! we found no addition for this parameter!!
      if(zz.gt.100) zz=zz/100
!
      mpiwarning: if(zz.ne.26) then
! give warning first time only!
         do i2=1,nundefmpi
            if(propid(zz)%symbol.eq.undefmpi(i2)) exit mpiwarning
         enddo
! these are MQMQA excess parameters
         if(zz.ge.34 .and. zz.le.36) goto 1005
         if(nundefmpi.lt.mundefmpi) then
            nundefmpi=nundefmpi+1
            undefmpi(nundefmpi)=propid(zz)%symbol
         else
            write(*,*)'3B too many model parameter identifier errors',mundefmpi
         endif
!
         write(*,1002)propid(zz)%symbol,trim(phlista(lokph)%name)
1002     format('3B *** Warning parameter ',a,&
              ' has no addition in ',a,' (or other phases)')
      endif mpiwarning
1005  continue
   endif lastcheck
   if(allocated(intlinks)) deallocate(intlinks)
   if(allocated(elinks)) deallocate(elinks)
!   write(*,*)'3B enter_parameter deallocated: ',gx%bmperr
!  write(*,1010)'enter_parameter 77: ',(phlista(lokph)%constitlist(i),i=1,6)
!1010 format(A,6I3)
2000 continue
!   if(associated(endmemrec%intpointer)) then
!      write(*,*)'3B line 3625 Leaving enter_parameter with an excess link',&
!           endmemrec%intpointer%antalint
! crash here means the interaction record is there but its property is gone
!      write(*,*)'3B line 3625 Value of typty ',&
!           (endmemrec%intpointer%propointer%extra
!     write(*,*)'without properties',associated(endmemrec%intpointer%propointer)
!   endif
   if(gx%bmperr.ne.0 .and. gx%bmperr.ne.4096 .and. gx%bmperr.ne.4376) then
      write(*,*)'3B Leaving enter_parameter with error ',gx%bmperr
   endif
   return
 end subroutine enter_parameter

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine enter_mqmqa_excess_param
!\begin{verbatim}
 subroutine enter_mqmqa_excess_param(lokph,endmemrec,typty,nint,jord,&
      ideg,lfun,refx)
! enter an mqmqa excess property linked from an endmember
! Claude 2026.10.12: rewritten, the previous version is kept below as
! enter_mqmqa_excess_param_old
   implicit none
   type(gtp_endmember), pointer :: endmemrec
   integer :: lokph, typty, nint, jord(2,*),lfun,ideg
   character refx*(*)
! nint is number of interaction constituents, lfun is function link
!\end{verbatim} %+
! The endmember is the alphabetically first constituent, sem, and the
! interacting constituents jord(2,1..nint) are in increasing order.
! A binary MQMQA parameter has 3 constituents (A/X, AB/X, B/X), nint=2,
! a ternary has 4 (one extra C/X), nint=3.
!
! The tree below the endmember (the same as for all other phases):
!   endmemrec%intpointer -> list of level 1 records linked by %nextlink
!   each record %highlink -> list of next level records linked by %nextlink
! each list ordered by increasing %fraclink(1).  The property records are
! linked from the record on level nint, %propointer -> %nextpr -> ...
! Records on lower levels may have no property record (for example the
! level 2 record of a ternary when there is no binary parameter).
!
   integer, dimension(24) :: intperm
   integer, dimension(:,:), allocatable :: intlinks
   type(gtp_interaction), pointer :: parent,intrec,previous,newintrec
   type(gtp_property), pointer :: proprec
   integer mint,ii,sem,parquad(5),mqconst(10),tersyslink,cation
!
   sem=endmemrec%fraclinks(1,1)
! check the number of constituents and their order
   if(nint.lt.2 .or. nint.gt.3) then
      write(*,10)nint+1
10    format('3B an MQMQA excess parameter must have 3 or 4 constituents, ',&
           'not ',i2)
      gx%bmperr=4399; goto 1000
   endif
   if(jord(2,1).le.sem) then
      write(*,12)sem,(jord(2,mint),mint=1,nint)
12    format('3B MQMQA excess constituents not in increasing order: ',4i4)
      gx%bmperr=4399; goto 1000
   endif
   do mint=2,nint
      if(jord(2,mint).le.jord(2,mint-1)) then
         write(*,12)sem,(jord(2,ii),ii=1,nint)
         gx%bmperr=4399; goto 1000
      endif
   enddo
   if(mqmqtdb .or. mqenter) write(*,14)lfun,sem,(jord(2,mint),mint=1,nint)
14 format('3B MQMQA excess: ',i5,' endmember: ',i3,', interaction: ',3i3)
!
! mqconst is used by mqmqa_add_tersys_link, number of quads and quad indices
   mqconst(1)=nint+1
   mqconst(2)=mqmqa_data%con2quad(sem)
   do mint=1,nint
      mqconst(mint+2)=mqmqa_data%con2quad(jord(2,mint))
   enddo
! intperm and intlinks are only used for FCC/BCC permutations
   intperm(1)=0
   allocate(intlinks(1,1))
!
! find or create one interaction record on each level 1..nint
! on level 1 the list starts at endmemrec%intpointer,
! on higher levels it starts at parent%highlink
   nullify(parent)
   levels: do mint=1,nint
      if(mint.eq.1) then
         intrec=>endmemrec%intpointer
      else
         intrec=>parent%highlink
      endif
      nullify(previous)
! the list is ordered, skip records with lower constituent index
      search: do while(associated(intrec))
         if(intrec%fraclink(1).ge.jord(2,mint)) exit search
         previous=>intrec
         intrec=>intrec%nextlink
      enddo search
      found: if(associated(intrec)) then
         if(intrec%fraclink(1).eq.jord(2,mint)) then
! this record exists already, continue to next level from it
            parent=>intrec
            cycle levels
         endif
      endif found
! create a new record and insert it before intrec (which may be null)
      call create_interaction(newintrec,mint,jord,intperm,intlinks)
      if(gx%bmperr.ne.0) goto 1000
      newintrec%nextlink=>intrec
      if(associated(previous)) then
         previous%nextlink=>newintrec
      elseif(mint.eq.1) then
         endmemrec%intpointer=>newintrec
      else
         parent%highlink=>newintrec
      endif
      if(mqter) write(*,20)mint,jord(2,mint)
20    format('3B created MQMQA interaction record at level ',i2,&
           ' for constituent ',i3)
      parent=>newintrec
   enddo levels
!
! parent is the record on level nint, add the property record last
   typty=ideg; ideg=0
! Claude 2026.10.15: check if this parameter exists (same type and powers),
! create_mqmqa_proprec stores type 1000/2000/3000 as 34/35/36, powers in extra
   proprec=>parent%propointer
   do while(associated(proprec))
      if(proprec%proptype.eq.33+typty/1000 .and. &
           proprec%extra.eq.typty-1000*(typty/1000)) then
         if(amendparameter) then
            proprec%degreelink(0)=lfun
            proprec%reference=adjustl(refx)
         else
            gx%bmperr=4376
         endif
         goto 1000
      endif
      proprec=>proprec%nextpr
   enddo
   if(.not.associated(parent%propointer)) then
      call create_mqmqa_proprec(parent%propointer,typty,ideg,lfun,refx)
      if(gx%bmperr.ne.0) goto 1000
      proprec=>parent%propointer
   else
      proprec=>parent%propointer
      do while(associated(proprec%nextpr))
         proprec=>proprec%nextpr
      enddo
      call create_mqmqa_proprec(proprec%nextpr,typty,ideg,lfun,refx)
      if(gx%bmperr.ne.0) goto 1000
      proprec=>proprec%nextpr
   endif
!
! Claude 2026.11.06: with several anions the quads of the parameter are
! found by mqmqa_excess2 from the interaction tree, no tersys link
   if(mqmqa_data%nan.ge.2) then
      proprec%asymdata%quad=0
      proprec%asymdata%alpha=0
      proprec%asymdata%beta=0
      proprec%asymdata%ternary=0
      proprec%asymdata%tersyslink=0
      proprec%asymdata%tcat=0
      goto 1000
   endif
! MQMQA data in the property record, parquad(1) is the AB/X quad index
   call convert_y2quadx(sem,nint,jord,parquad)
   if(gx%bmperr.ne.0) goto 1000
   proprec%asymdata%quad=parquad(1)
   proprec%asymdata%alpha=parquad(2)
   proprec%asymdata%beta=parquad(3)
   proprec%asymdata%ternary=parquad(4)
   proprec%asymdata%tersyslink=0
   proprec%asymdata%tcat=0
!
! for a ternary parameter add link to tersys and the ternary cation
   if(nint.eq.3) then
      if(.not.allocated(tersys)) then
         write(*,900)
900      format('3B The tersys array not allocated')
         gx%bmperr=4399; goto 1000
      endif
      tersyslink=0
      call mqmqa_add_tersys_link(mqconst,tersyslink,cation)
      if(gx%bmperr.ne.0) goto 1000
      proprec%asymdata%tersyslink=tersyslink
      proprec%asymdata%tcat=cation
      if(mqter) write(*,905)tersyslink,cation
905   format('3B added link ',i3,' to ternary array with cation',i3)
   endif
! this routine by Claude is 150 lines
1000 continue
   return
 end subroutine enter_mqmqa_excess_param

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine enter_mqmqa_excess_param_old
!\begin{verbatim} ! this version is 450 lines ... suck
 subroutine enter_mqmqa_excess_param_old(lokph,endmemrec,typty,nint,jord,&
      ideg,lfun,refx)
! enter an mqmqa excess property linked from an endmember
! Claude 2026.10.12: OLD VERSION, not used, replaced by the routine above
   implicit none
   type(gtp_endmember), pointer :: endmemrec,extraem
   integer :: lokph, typty, nint, jord(2,*),lfun,ideg
   character refx*(*)
! nint is number of interaction constituents, lfun is function link
!\end{verbatim} %+
! to avoid messing aruond with the OC normal excess
   integer, dimension(24) :: intperm
   integer, dimension(:,:), allocatable :: elinks
   integer, dimension(:,:), allocatable :: intlinks
   type(gtp_interaction), pointer :: intrec,lastint,newintrec,linktohigh
   type(gtp_interaction), pointer :: temp
   type(gtp_property), pointer :: proprec,lastprop,savedproplink
! mqconst should include all constituents involved in the interaction
   integer ii,ij,mint,sem,level,first,parquad(5),mqconst(10),tersyslink,cation
   integer spix,lokcs,depth,zz
! for debugging (probably needed many times more)
   character*24, allocatable, dimension(:) :: constnames
! The mqmqa excess has no degree and minimum 3 constituents in addition
! to the enemember.  Two or 3 of these are A/X type and one AB/X type
! there can be several property records to a single excess record
!
! jord(1,...) are sublattices, MQMQA has only one sublattice
! jord(2,...) are constituents nint is number of interactions
!
! mqconst should have constituent indices to handle ternary asymmetries in mqmqa
! Claude 2026.10.11: include the endmember sem (the lowest constituent, which
! can be an A/X quad, e.g. K/CL for LINA/CL,K/CL,LI/CL,NA/CL) and convert
! constituent indices to quad indices as quad2cat expects quad indices
   depth=0
   sem=endmemrec%fraclinks(1,1)
   mqconst(1)=nint+1
   mqconst(2)=mqmqa_data%con2quad(sem)
   do mint=1,nint
      mqconst(mint+2)=mqmqa_data%con2quad(jord(2,mint))
   enddo
!
   mint=0
   intrec=>endmemrec%intpointer
   if(mqmqtdb .or. mqenter) then
     if(associated(intrec)) then
        write(*,10)mint,nint,lfun,intrec%fraclink(1),sem,(jord(2,ii),ii=1,nint)
     else
        write(*,10)mint,nint,lfun,-1,sem,(jord(2,ii),ii=1,nint)
     endif
10   format(/'3B line 3961 at ENDMEMBER: ',2i3,i5,5x,i3,i2,', jord: ',6i3)
   endif
!  
! would like to know the constiteunts names, not just numbers ...
! is mint,jord(2..) are constituent indices, how to convert to species names
! lokph is phase record
   ii=size(phlista(lokph)%constitlist)
   allocate(constnames(ii))
   do spix=1,ii
      lokcs=phlista(lokph)%constitlist(spix)
      constnames(spix)=splista(lokcs)%symbol
   enddo
! debug information
   debug1: if(mqter) then
!      write(*,11)(trim(constnames(spix)),spix=1,ii)
11    format('3B line 3973: ',20(a,1x))
      write(*,12)endmemrec%fraclinks(1,1),constnames(endmemrec%fraclinks(1,1))
12    format('3B endmember const: ',i3,2x,a)
      write(*,13)(jord(2,ii),trim(constnames(jord(2,ii))),ii=1,nint)
13    format('3B interation const:',4(i3,2x,a))
!      write(*,13)(trim(constnames(jord(2,ii))),ii=1,nint)
!13    format('3B interation const:',4(1x,a))
   endif debug1
!
! intperm, elinks and intlinks not needed here, used for FCC/BCC permutations
   intperm(1)=0
   allocate(intlinks(1,1))
! note: endmemrec%intpointer must be nullified when endmember is created
!
! --------------------------------------------------------------------
!
   level=-1
! level -1 means intrec record linked from endmember and
!                            intrec%nextlin from current endmember%intpointer
!        0 means intrec record is on lower level set %nextlink
!        1 means intrec record is on same level  set %highlink
   nullify(lastint)
! level1 is the first level below endmembers
! newintrec is allocated and mint index and jord fractions
! nint is the number of interactions that must be found or created
   mint=1
100 continue
   findint: if(.not.associated(intrec)) then
! there is no record, create one ======================================
! This can be the first interaction for this endmember or it can be
! added at the end or in the middle of the intrec tree or
! at a level above the previous record
! It must be linked from a previous record or the endmember 
!      if(associated(lastint)) then
!         write(*,150)1,level,mint,nint,lfun,jord(2,mint),&
!              lastint%fraclink(1),associated(lastint%nextlink),&
!              associated(lastint%highlink)
!150      format('3B creating intrec at ',i1,':',4i3,5x,i5,', lastint:',i3,2l2)
!      else
!         write(*,150)1,level,mint,nint,lfun,jord(2,mint)
!      endif
      call create_interaction(newintrec,mint,jord,intperm,intlinks)
      if(gx%bmperr.ne.0) goto 1000
      depth=depth+1
      if(mqter) then
         write(*,155)depth,level,mint,nint,jord(2,mint)
155      format('3B created interaction ',4i3,', for constituent: ',i3)
         write(*,154)jord(2,mint),constnames(jord(2,mint))
154      format('3B interaction const: ',i3,2x,a)
! set the links to this new interaction record 
      endif
      tohere: if(level.eq.-1) then
! if level=-1 this is the first interaction or replaces the previous first
!         if(associated(endmemrec%intpointer)) then
!            write(*,*)'3B are we here 44?'
!            write(*,156)endmemrec%intpointer%fraclink(1)
!156         format('3B Inserting at endmember before interaction to ',i3)
!         else
!            write(*,157)endmemrec%fraclinks(1,1)
!157         format('3B First interaction at endmember',i3)
!         endif
!         write(*,*)'3B are we here 17?'
!         write(*,*)'3B bug? ',associated(newintrec)
         newintrec%nextlink=>endmemrec%intpointer
         endmemrec%intpointer=>newintrec
         level=0
!         write(*,*)'3B endmember interaction set to',jord(2,mint)
      elseif(level.eq.0) then
! we have added a record on a higher level than previous record
! if level=0 the previous record on lower level. set lastint%highlink
         if(associated(lastint%highlink)) then
            write(*,*)'3B highlink already set 2',intrec%fraclink(1)
            stop
         endif
         write(*,158)lastint%fraclink(1)
158      format('3B Adding a higher interaction to ',i3)
         lastint%highlink=>newintrec
      else
! if level=1 we have already found records on this level, set lastint%nextlink
! evidently that link was empty otherwise we had found a record
         if(mqter) write(*,158)lastint%fraclink(1)
159      format('3B Add interaction on same level as ',i3)
         lastint%nextlink=>newintrec
      endif tohere
! we have a new record which is linked to previous records
! maybe add some data or continue searching up or on same level
      intrec=>newintrec
      lastint=>intrec
!      write(*,*)'3B do we need more interaction records?',mint,nint
      data1: if(mint.lt.nint) then
! mint < nint, we need higher order intrec -----------------------------------
! there are more constituents for this parameter, create higher level
         mint=mint+1
! the link back will be to a lower level
         level=0
! the highlink should already be nullified and record will be created above
         if(mqter) write(*,160)mint,nint
160      format('3B adding record at higher level',2i3)
         nullify(intrec%highlink)
         intrec=>intrec%highlink
         goto 100
      elseif(mint.eq.nint) then
! If mint=nint this is the last, add property data --------------------------
! we must save data, there can not be any previous property record
         typty=ideg; ideg=0
         proprec=>intrec%propointer
         if(associated(proprec)) then
            do while(associated(proprec%nextpr))
! there can be several property records
               proprec=>proprec%nextpr
            enddo
! this routine is in gtp3G.F90
            write(*,120)typty,lfun,associated(intrec)
120         format('3B adding second property record 1A',2i5,l2)
            call create_mqmqa_proprec(proprec%nextpr,typty,ideg,lfun,refx)
         else
            write(*,121)typty,lfun,associated(intrec)
121         format('3B creating property record 1B:',2i5,l2)
            call create_mqmqa_proprec(intrec%propointer,typty,ideg,lfun,refx)
         endif
         if(gx%bmperr.ne.0) then
            write(*,*)'3B error creating property',gx%bmperr
            goto 1000
         endif
!         write(*,*)'3B Back from create propery record',associated(proprec)
         proprec=>intrec%propointer
         do while(associated(proprec%nextpr))
! there can be several property records
            write(*,312)
312         format('3B there should be no trailing property records')
            stop
            proprec=>proprec%nextpr
         enddo
!         write(*,*)'3B associated? ',associated(proprec)
! For a MQMQA excess parameter we need to store the index of the AB/X quad
! and which the index of the A/X and B/X (and sometices C/X) quads
! A/X and B/X in alphabetical order, the C/X last
!         write(*,334)'yfrac',sem,(jord(2,ii),ii=1,nint)
334      format('3B call convert for constituent ',a,i3,' interactions: ',10i3)
         call convert_y2quadx(sem,nint,jord,parquad)
         if(gx%bmperr.ne.0) goto 1000
!         write(*,334)'quad',(parquad(ii),ii=1,nint)
! these are the indices for quad and aymmetric compvar ...
!         write(*,*)'3B back from convert_y2quadx 1'
! Are they really needed??
         proprec%asymdata%quad=parquad(1)
         proprec%asymdata%alpha=parquad(2)
         proprec%asymdata%beta=parquad(3)
         proprec%asymdata%ternary=parquad(4)
!         write(*,335)parquad
!335      format('3B saved in propery quad mm:',5i3)
         write(*,335)depth,trim(constnames(endmemrec%fraclinks(1,1))),&
              (trim(constnames(jord(2,zz))),zz=1,depth)
335      format('3B line 4130 param:',i2,1x,a,(',',a))
         exit findint
      else !-----------------------------------------------------------------
! we should never have mint lesser than nint !!!
         write(*,*)'3B serious error in algorithm mint<nint',mint,nint
         stop
      endif data1
   else  ! here we have found an intrec =====================================
! we have found an interaction record, intrec has some data
      if(mqmqtdb) write(*,340)level,mint,intrec%fraclink(1),jord(2,mint)
340   format('3B Found interaction at level ',2i2,3x,2i3)
      order: if(intrec%fraclink(1).lt.jord(2,mint)) then
! continue search on this level
!         write(*,*)'3B next record on same level',associated(intrec%nextlink)
         lastint=>intrec
         intrec=>intrec%nextlink
         level=1
         goto 100
      elseif(intrec%fraclink(1).eq.jord(2,mint)) then
! we have found an interaction record with correct constituent on this level
! mint is current levet, nint is final level
         write(*,344)typty,(jord(2,zz),zz=1,mint)
344      format('3B Same constituents',i4,3x,2i3,3x,i5,3x,2i3)
         if(mint.eq.nint) then
! we have to add a second property!!
            proprec=>intrec%propointer
            do while(associated(proprec%nextpr))
! there can be several property records
               proprec=>proprec%nextpr
            enddo
            typty=ideg; ideg=0
! add a property record
!            write(*,*)'3B adding a second property record 2'
            call create_mqmqa_proprec(proprec%nextpr,typty,ideg,lfun,refx)
            if(gx%bmperr.ne.0) then
               write(*,*)'3B error code',gx%bmperr
               goto 1000
            endif
! add particular MQMQA data TO LAST proprec
            proprec=>intrec%propointer
            do while(associated(proprec%nextpr))
! we need to find the last property record
! THIS WAS TRICKY TO UNDERSTAND!!!
               proprec=>proprec%nextpr
            enddo
            call convert_y2quadx(sem,nint,jord,parquad)
            if(gx%bmperr.ne.0) goto 1000
            proprec%asymdata%quad=parquad(1)
            proprec%asymdata%alpha=parquad(2)
            proprec%asymdata%beta=parquad(3)
            proprec%asymdata%ternary=parquad(4)
            exit findint
         else
!--------------------------------------------------------------------------
! go to higher level, %highlink can be empty 
!           write(*,234)intrec%fraclink(1),mint,nint,associated(intrec%highlink)
!234         format('3B goto higher level',3i3,l2)
            mint=mint+1; level=0
            lastint=>intrec
            intrec=>intrec%highlink
            goto 100
         endif
      elseif(intrec%fraclink(1).gt.jord(2,mint)) then
! insert new interaction before this one ======================================
! Maybe also change link from endmember if level=-1
         write(*,367)2,typty,constnames(sem),(constnames(jord(2,zz)),zz=1,mint)
367      format('3B insert excess before: ',i2,i5,1x,4(1x,a))
         call create_interaction(newintrec,mint,jord,intperm,intlinks)
         if(gx%bmperr.ne.0) goto 1000
         if(level.eq.-1) then
! this should be the record linked from the endmember
            newintrec%nextlink=>endmemrec%intpointer
            endmemrec%intpointer=>newintrec  ! here it is needed !!!!
!            write(*,*)'3B endmember interaction set to',jord(2,mint)
         elseif(level.eq.0) then
! we found this from a lower level, this whould replace highlink in lastint
! and insert that as nextlink in new record
!            write(*,370)intrec%fraclink(1),mint,nint
!370         format('3B inserting a constituent ',i3,' before current',2i3)
            if(associated(lastint%highlink)) then
               newintrec%nextlink=>lastint%highlink
               lastint%highlink=>newintrec
            endif
         else
! just save the link to the new record  in lastint%nextlink
            lastint%nextlink=>newintrec
         endif
         intrec=>newintrec
         lastint=>intrec
         data2: if(mint.lt.nint) then
            level=0
            goto 100
         elseif(mint.eq.nint) then
!            write(*,*)'3B create property record 3',mint,nint,lfun
! there can be several property records, this will be added last
            proprec=>intrec%propointer
            if(associated(proprec%nextpr)) then
               do while(associated(proprec%nextpr))
! there can be several property records
                  proprec=>proprec%nextpr
               enddo
               call create_mqmqa_proprec(proprec%nextpr,typty,ideg,lfun,refx)
            else
               call create_mqmqa_proprec(intrec%propointer,typty,ideg,lfun,refx)
            endif
            if(gx%bmperr.ne.0) goto 1000
! add particular MQMQA data TO THE LAST RECORD
            proprec=>intrec%propointer
            do while(associated(proprec%nextpr))
! there can be several property records
               proprec=>proprec%nextpr
            enddo
            call convert_y2quadx(sem,nint,jord,parquad)
            if(gx%bmperr.ne.0) goto 1000
            proprec%asymdata%quad=parquad(1)
            proprec%asymdata%alpha=parquad(2)
            proprec%asymdata%beta=parquad(3)
            proprec%asymdata%ternary=parquad(4)
            exit findint
         else
            write(*,*)'3B Algorithm is wrong'
            stop
         endif data2
      endif order
   endif findint
! for ternary MQMQA parameter add link to tersys to simplify calculations
   if(.not.allocated(tersys)) then
      write(*,900)
900   format('3B The tersys array not allocated')
   else
      tersyslink=0
      call mqmqa_add_tersys_link(mqconst,tersyslink,cation)
! add this index both to intrec and proprec ,,,,
      if(tersyslink.gt.0) then
!         intrec%tersyslink=tersyslink
         proprec%asymdata%tersyslink=tersyslink
!         proprec%asymdata%cat3=cation
         proprec%asymdata%tcat=cation
         write(*,905)tersyslink,cation
905      format('3B added link ',i3,' to ternary array with cation',i3)
      endif
   endif
!   write(*,*)'3B we are here!',associated(intrec),mint,nint,jord(2,1:nint)
!
1000 continue
   return
 end subroutine enter_mqmqa_excess_param_old

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine create_mqmqa_excessprop
!\begin{verbatim}
 subroutine create_mqmqa_excessprop(asymdata,sem,nint,jord)
! creates a particular mqmqa excess property record
   implicit none
   type(gtp_asymprop) :: asymdata
   integer :: sem, nint, jord(2,*)
!\end{verbatim} %+
   integer ii,jj,pair
! we may have to find species records to find the mixed quad and alphabetical 
!   write(*,100)asymdata%ppow,asymdata%qpow,asymdata%rpow,sem,&
!        (jord(2,ii),ii=1,nint)
100 format('3B in mqmqa_excessprop: powers:',3i2,', const: ',10i3)
! the values needed here have been collected in the path up to here
! Two other emquads should have the same elements as in the quad outside enquads
! They whould be ordered alphabetically in quad_ii and quad_jj
!   pair=0
!   semloop: do ii=1,mqmqa_data%ncat
!      if(mqmqa_data%emquad(ii).eq.sem) exit semloop
!   enddo semloop
! sem is the mixed quad AB/X
!   pair=sem
!   goto 180
!110 contiinue
!   int: do jj=1,nint
!      do ii=1,mqmqa_data%ncat
!         if(mqmqa_data%emquad(ii).eq.jord(jj)) cycle int
!      enddo
!      goto 110
!   enddo int
! this interaction constituent is the pair quad
!110 pair=jord(jj)
! the pair quad is among jord(1..nint)
!120 continue
!
! The quad is the index to the fraction to quads
   asymdata%quad=1
! the index to ij and ji composition in allonone
   asymdata%alpha=1
! if there is a ternary c/X quad this is the index to the y_ik fraction
   asymdata%ternary=1
! powers already set  ??
   write(*,200)asymdata%ppow,asymdata%qpow,asymdata%rpow
200 format('3B powers: ',3i3)
!
1000 continue
   return
 end subroutine create_mqmqa_excessprop

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine fccpermuts
!\begin{verbatim}
 subroutine fccpermuts(lokph,nsl,iord,noperm,elinks,nint,jord,intperm,intlinks)
! finds all fcc/hcp permutations needed for this parameter
! The order of elements in the sublattices is irrelevant when one has F or B
! ordering as all permutations are stored in one place (with some exceptions)
! Thus the endmembers are ordered alphabetically in the sublattices and also
! the interaction parameters.  Max 2 levels of interactions allowed.
   implicit none
   integer, dimension(*) :: iord,intperm
   integer, dimension(2,*) :: jord
   integer lokph,nsl,noperm,nint
!\end{verbatim} %+
   integer l2,ll,ib,again,clink,lshift,mshift,a211
   integer odd,inz,ip,iqq1,iqq2,isp,jb,jp,jsp,l3,level1,level2,isp2
   integer level2perm,lj,loksp,lsp,niqq1,nl1,nl2,nll,np,nq,nz,iz,jz,kz
   integer ls,mint
   character pch*64
   integer, dimension(4) :: elal,esame
   integer, dimension(:,:), allocatable :: elinks
   integer, dimension(:,:), allocatable :: intlinks
   logical notsame
   character carr*64
!   integer, dimension(3) :: esame
!
!-------------------------------------------------------------------
!
! This is a very long and messy subroutine and it calls others that are
! equally complicated.  It is important it is understandable and correct,
! all possible cases has not been tested.  Do not try to simplify it by making
! it more messy, this subroutine is not important for calculating speed
! but the structure it creates is important for speed.
! The corresponing routine for bcc permutations is even worse ... unfinished ...
!
!-------------------------------------------------------------------
!
!   write(*,7)lokph,nsl,nint,noperm
7  format('3B In fccpermuts: ',4i4)
!   if(nint.eq.2) then
!      write(*,501)'3B fccpermuts1: ',jord(1,1),jord(2,1),jord(1,2),jord(2,2)
!   endif
! I assume the ordering is in the first 4 sublattices, that could be changed
   if(nsl.lt.4) then
      write(*,*)'3B There must be at least 4 sublattices for fcc/hcp option'
      gx%bmperr=4267; goto 1000
   endif
   if(nint.gt.2) then
      write(*,*)'3B Maximum 2nd level interaction with option F'
      gx%bmperr=4268; goto 1000
   endif
! rearrange constituents in alphabetcal order in the sublattices,
! change interactions also!
!  write(*,11)'3B fp1: ',(iord(iz),iz=1,4),nint,((jord(jz,kz),jz=1,2),kz=1,nint)
11 format(a,4i4,' interactions: ',i2,4i4)
   do l2=1,4
      if(iord(l2).gt.0) then
         loksp=phlista(lokph)%constitlist(iord(l2))
         elal(l2)=splista(loksp)%alphaindex
      else
         elal(l2)=iord(l2)
      endif
   enddo
!  write(*,11)'3B fp2: ',(elal(iz),iz=1,4),nint,((jord(jz,kz),jz=1,2),kz=1,nint)
   again=1
   lagain: do while(again.ne.0)
! yet another messy sorting 
      again=0
      do l2=1,3
         do ll=l2+1,4
            equal: if(elal(ll).lt.elal(ll-1)) then
               again=1
               ib=elal(ll)
               elal(ll)=elal(ll-1)
               elal(ll-1)=ib
!               write(*,*)'3B call 1',ll-1,elal(ll-1)
               call findconst(lokph,ll-1,elal(ll-1),iord(ll-1))
               if(gx%bmperr.ne.0) goto 1000
!               write(*,*)'3B call 2',ll,elal(ll)
               call findconst(lokph,ll,elal(ll),iord(ll))
               if(gx%bmperr.ne.0) goto 1000
! if there are interacting constituents in ll or ll-1 shift them also
               do lj=1,nint
                  if(jord(1,lj).eq.ll) then
! write(*,21)'3B fpi1: ',lj,jord(1,lj),jord(2,lj)
21 format(a,i2,2i4)
                     jord(1,lj)=ll-1
                     loksp=phlista(lokph)%constitlist(jord(2,lj))
                     ib=splista(loksp)%alphaindex
!                     write(*,*)'3B call 3',ll-1,ib
                     call findconst(lokph,ll-1,ib,jord(2,lj))
                     if(gx%bmperr.ne.0) goto 1000
! write(*,21)'3B fpi2: ',lj,jord(1,lj),jord(2,lj)
                  elseif(jord(1,lj).eq.ll-1) then
! write(*,21)'3B fpi3: ',lj,jord(1,lj),jord(2,lj)
                     jord(1,lj)=ll
                     loksp=phlista(lokph)%constitlist(jord(2,lj))
                     ib=splista(loksp)%alphaindex
!                     write(*,*)'33B call 4',ll,ib
                     call findconst(lokph,ll,ib,jord(2,lj))
                     if(gx%bmperr.ne.0) goto 1000
! write(*,21)'3B fpi4: ',lj,jord(1,lj),jord(2,lj)
                  else
!                     write(*,23)'3B No interactions in sublattice: ',jord(1,lj)
23 format(a,2i3)
                  endif
               enddo
            endif equal
         enddo
      enddo
   enddo lagain
! elements are now ordered in alphabetical order over the sublattices
! find how many equal
!   if(nint.eq.2) then
!      write(*,501)'3B fccpermuts2A: ',jord(1,1),jord(2,1),jord(1,2),jord(2,2)
!   endif
   esame=0
   ib=1
   esame(ib)=1
   do ll=2,4
      if(elal(ll).eq.elal(ll-1)) then
         esame(ib)=esame(ib)+1
      else
         ib=ib+1
         esame(ib)=1
      endif
   enddo
   if(jord(1,1).ne.jord(1,2)) then
! we can have a case AX:AY:A:A and it should not be changed to AXY:A:A:A !!!
      notsame=.true.
   else
      notsame=.false.
   endif
! we must rearrange interactions so they are in the first sublattice with
! the same endmember element for each level separately
! This is probably redundant as decode_constarr also sorts
   do l2=1,nint
      ib=elal(jord(1,l2))
      do ll=1,jord(1,l2)-1
         if(elal(ll).eq.ib) then
!            write(*,*)'3B Shifting interacting constituent to sublattice: ',ll
            nll=ll
            if(l2.eq.2 .and. notsame) then
! if interactions should not be in same sublattice but with the same element
! in the endmember, increment ll to interact in next sublattice.  It should
! be the same endmember constituent there!
               if(ll.eq.jord(1,1)) nll=ll+1
!               write(*,*)'3B nll: ',ll,nll
            endif
            jord(1,l2)=nll
            loksp=phlista(lokph)%constitlist(jord(2,l2))
            ib=splista(loksp)%alphaindex
!            write(*,*)'3B call 5',nll,ib
            call findconst(lokph,nll,ib,jord(2,l2))
            if(gx%bmperr.ne.0) goto 1000
         endif
      enddo
   enddo
!   if(nint.eq.2) then
!      write(*,501)'3B fccpermuts2B: ',jord(1,1),jord(2,1),jord(1,2),jord(2,2)
!   endif
!  write(*,11)'3B fp3: ',(elal(iz),iz=1,4),nint,((jord(jz,kz),jz=1,2),kz=1,nint)
!   write(*,11)'3B fp4: ',(iord(iz),iz=1,4)
! make sure that any interaction is connected to the first possible endmember
! for example A:A,B:B:B should be changed to A,B:A:B:B
! Also A,C:A,B:A:A should be A,B:A,C:A:A to have a unique record
   do l2=1,nint
      lj=jord(1,l2)
      do ll=1,lj-1
! ll must be less than 4 in this loop
         equalem: if(elal(ll).eq.elal(lj)) then
            if(l2.eq.1 .or. .not.notsame) then
               jord(1,l2)=ll
               loksp=phlista(lokph)%constitlist(jord(2,l2))
               ib=splista(loksp)%alphaindex
!               write(*,*)'3B call 6',ll,ib
               call findconst(lokph,ll,ib,jord(2,l2))
               if(gx%bmperr.ne.0) goto 1000
            else
! l2 must be 2 here, i.e. second order interaction
               loksp=phlista(lokph)%constitlist(jord(2,1))
               ib=splista(loksp)%alphaindex
               loksp=phlista(lokph)%constitlist(jord(2,2))
               jb=splista(loksp)%alphaindex
               if(jb.lt.ib) then
! change them so the lowest constituent comes first in sublattice order
!                  write(*,*)'3B call 7',ll,jb
                  call findconst(lokph,ll,jb,jord(2,1))
                  if(gx%bmperr.ne.0) goto 1000
!                  write(*,*)'3B call 8',lj,ib
                  call findconst(lokph,lj,ib,jord(2,2))
                  if(gx%bmperr.ne.0) goto 1000
!                  write(*,*)'3B exchange: ',ib,jb,jord(2,1),jord(2,2)
               else
! The interactions should not be in same sublattice, the next sublattice
! must have the same endmember constituent as jord(1,1), put it there
                  if(ll.eq.jord(1,1)) then
                     nll=ll+1
                  else
                     nll=ll
                  endif
                  jord(1,l2)=nll
                  loksp=phlista(lokph)%constitlist(jord(2,l2))
                  ib=splista(loksp)%alphaindex
!                  write(*,*)'3B call 9',nll,ib
                  call findconst(lokph,nll,ib,jord(2,l2))
                  if(gx%bmperr.ne.0) goto 1000
               endif
            endif
         endif equalem
      enddo
   enddo
!   if(nint.eq.2) then
!      write(*,501)'3B fccpermuts2C: ',jord(1,1),jord(2,1),jord(1,2),jord(2,2)
!   endif
!--------------------------------
! now we can calculate the number of endmember permutations
! Generate also all endmember links in elinks to be stored in endmember record
   lshift=phlista(lokph)%nooffr(1)
   if(esame(1).eq.4) then
! all 4 equal
      noperm=1
      allocate(elinks(nsl,noperm))
      do ll=1,nsl
         elinks(ll,1)=iord(ll)
      enddo
   elseif(esame(1).eq.3) then
! first 3 equal, one different: A:A:A:B; A:A:B:A; A:B:A:A; B:A:A:A
      noperm=4
      allocate(elinks(nsl,noperm))
      do np=1,noperm
         do ll=1,nsl
            elinks(ll,np)=iord(ll)
         enddo
         if(np.lt.4) then
! shift the single different element forward step by step
            ib=iord(4-np)+lshift
            iord(4-np)=iord(5-np)-lshift
            iord(5-np)=ib
         endif
      enddo
   elseif(esame(1).eq.2) then
      if(esame(2).eq.2) then
! the two first equal and also last two: A:A:B:B
! A:B:A:B; A:B:B:A; B:A:B:A; B:B;A:A; B:A:A:B
! I have no idea how to make this into a loop so I handle each separately
         noperm=6
         allocate(elinks(nsl,noperm))
         np=1
         do ll=1,nsl
            elinks(ll,np)=iord(ll)
         enddo
! shift sublattice 2 and 3: A:B:A:B
         ib=iord(2)+lshift
         iord(2)=iord(3)-lshift
         iord(3)=ib
         np=np+1
         do ll=1,nsl
            elinks(ll,np)=iord(ll)
         enddo
! shift sublattice 3 and 4: A:B:B:A
         ib=iord(3)+lshift
         iord(3)=iord(4)-lshift
         iord(4)=ib
         np=np+1
         do ll=1,nsl
            elinks(ll,np)=iord(ll)
         enddo
! shift sublattice 1 and 2: B:A:B:A
         ib=iord(1)+lshift
         iord(1)=iord(2)-lshift
         iord(2)=ib
         np=np+1
         do ll=1,nsl
            elinks(ll,np)=iord(ll)
         enddo
! shift sublattice 2 and 3: B:B:A:A
         ib=iord(2)+lshift
         iord(2)=iord(3)-lshift
         iord(3)=ib
         np=np+1
         do ll=1,nsl
            elinks(ll,np)=iord(ll)
         enddo
! shift sublattice 2 and 4 (double lenght): B:A:A:B
         ib=iord(2)+2*lshift
         iord(2)=iord(4)-2*lshift
         iord(4)=ib
         np=np+1
         do ll=1,nsl
            elinks(ll,np)=iord(ll)
         enddo
      else
! the first two equal and last 2 different: A:A:B:C
         a211=1
         noperm=12
         allocate(elinks(nsl,noperm))
         call fccpe211(1,elinks,nsl,lshift,iord)
      endif
   elseif(esame(2).eq.3) then
! first different and last 3 equal: A:B:B:B; B:A:B:B; B:B:A:B; B:B:B:A
      noperm=4
      allocate(elinks(nsl,noperm))
      do np=1,noperm
         do ll=1,nsl
            elinks(ll,np)=iord(ll)
         enddo
         if(np.lt.4) then
! shift the single different element backward step by step
            ib=iord(np)+lshift
            iord(np)=iord(np+1)-lshift
            iord(np+1)=ib
         endif
      enddo
   elseif(esame(2).eq.2) then
! two equal but first and last different
      a211=2
      noperm=12
      allocate(elinks(nsl,noperm))
      call fccpe211(2,elinks,nsl,lshift,iord)
   elseif(esame(3).eq.2) then
! first two different but last two equal
      a211=3
      noperm=12
      allocate(elinks(nsl,noperm))
      call fccpe211(3,elinks,nsl,lshift,iord)
   else
! all 4 different
      noperm=24
      allocate(elinks(nsl,noperm))
      call fccpe1111(elinks,nsl,lshift,iord)
   endif
! always skip debug output of endmembers for interaction parameters
   intperm(1)=0
!   if(nint.eq.2) then
!      write(*,501)'3B fccpermuts3D: ',jord(1,1),jord(2,1),jord(1,2),jord(2,2)
!   endif
   if(nint.eq.0) goto 200
! uncomment next line to have debug output
   goto 200
!--------------------
! debug output of endmembers after rearranging
   carr='fp6: '
   ib=6
   l3=1
   do ll=1,4
      if(elal(ll).gt.0) then
         l2=len_trim(splista(species(elal(ll)))%symbol)
         write(carr(ib:),16)splista(species(elal(ll)))%symbol(1:l2)
16       format(a)
         ib=ib+l2
      else
         carr(ib:)='*'
         ib=ib+1
      endif
17    continue
      if(l3.le.nint) then
         if(jord(1,l3).eq.ll) then
            loksp=phlista(lokph)%constitlist(jord(2,l3))
            l2=len_trim(splista(loksp)%symbol)
            write(carr(ib:),18)splista(loksp)%symbol(1:l2)
18          format(',',a)
            ib=ib+l2+1
            l3=l3+1
            goto 17
         endif
      endif
      if(ll.lt.4) carr(ib:ib)=':'
      ib=ib+1
   enddo
   write(*,19)carr(1:ib)
   write(*,19)' fp7: ',esame,noperm
19 format('3B ',a,4i3,i5)
! More debug output: all endmember permutations
   do np=1,noperm
! listing indices in constituent list (stored in endmember record)
      write(*,31)np,(elinks(ll,np),ll=1,nsl)
31    format('3B elinks: ',i3,3x,10i4)
   enddo
   do np=1,noperm
! Easier to check listing of permutations using constituent names
      carr=' '
      ib=1
      do ll=1,nsl
         if(elinks(ll,np).gt.0) then
            loksp=phlista(lokph)%constitlist(elinks(ll,np))
            l2=len_trim(splista(loksp)%symbol)
            write(carr(ib:),32)splista(loksp)%symbol(1:l2)
32          format(a,':')
            ib=ib+l2+1
         else
            carr(ib:)='*:'
            ib=ib+2
         endif
      enddo
      write(*,33)np,carr
33    format('3B emperm ',i3,': ',a)
   enddo
! debug output of endmembers end
!--------------------
200 continue
! done arranging component array and permutations of endmembers
   if(nint.eq.0) then
      goto 1000
   endif
!===============================================
! Now the 1st level interactions ... store in intlinks(1..2)
   allocate(intlinks(2,100))
! intperm(1)=number of interaction permutations on level 1 for each endmember
!   on level 1 each endmember permutation has the same
! intperm(2)=total number of permutation links for level 1
! intperm(3..) used for 2nd level
   select case(noperm)
   case default ! error
!      write(*,*)'3B Unknown case for endmemeber permutations: ',noperm
      gx%bmperr=4269
!----------
   case(1) ! A:A:A:A
!      if(nint.eq.2) then
!         write(*,501)'3B fccpermuts4: ',jord(1,1),jord(2,1),jord(1,2),jord(2,2)
!      endif
      if(jord(1,1).ne.1) then
!         write(*,*)'3B Interaction must be in sublattice 1'
         gx%bmperr=4270; goto 1000
      endif
      intperm(1)=4
      intperm(2)=4
      clink=jord(2,1)
! set links to interaction with same element in all 4 sublattices
      do l2=1,4
         intlinks(1,l2)=l2
         intlinks(2,l2)=clink
         clink=clink+lshift
      enddo
      level1=1
!----------
   case(4) ! A:A:A:B and A:B:B:B
      if(esame(1).eq.3) then
         if(jord(1,1).eq.1) then
! the interaction must be AX:A:A:B
            call fccint31(jord,lshift,intperm,intlinks)
            level1=2
         else
! the interaction must be A:A:A:BX
            intperm(1)=1
            intperm(2)=4
            intlinks(1,1)=4
            intlinks(2,1)=jord(2,1)
            do ll=2,4
               intlinks(1,ll)=5-ll
               intlinks(2,ll)=intlinks(2,ll-1)-lshift
            enddo
            level1=3
         endif
      elseif(jord(1,1).eq.2) then
! the interaction must be A:BX:B:B
         call fccint31(jord,lshift,intperm,intlinks)
         level1=4
      else
! the interaction must be AX:B:B:B
         intperm(1)=1
         intperm(2)=4
         intlinks(1,1)=1
         intlinks(2,1)=jord(2,1)
         do ll=2,4
            intlinks(1,ll)=ll
            intlinks(2,ll)=intlinks(2,ll-1)+lshift
         enddo
         level1=5
      endif
!----------
   case(6) ! A:A:B:B
      call fccint22(jord,lshift,intperm,intlinks)
      level1=6
!----------
   case(12) ! A:A:B:C; A:B:B:C; A:B:C:C
      if(a211.eq.jord(1,1)) then
         call fccint211(a211,jord,lshift,intperm,intlinks)
         level1=7
      else
! 2017.03.15, looking for bug and had some difficulties to understand
! here we set the first interaction with one of the single constituents
! we have to find the permutation of the endmember component in 4 sublattices
! starting from sublattice 1.  There are 12 endemember permutations
!         write(*,666)a211,lshift,jord(1,1),jord(2,1),jord(1,2),jord(2,2)
666      format('3B jord mm: ',2i4,2x,2i4,2x,2i4,' <<<<<<<<<<<<<<<<<<<<<<<<<<')
! jord(1,1) is first interacting sublattice
! jord(2,1) is first interacting constituent index counted from first sublattice
         intperm(1)=1
         intperm(2)=noperm
         l2=jord(1,1)
! This is the endmember component of the interaction parameter
         ib=phlista(lokph)%constitlist(elinks(l2,1))
         intlinks(1,1)=jord(1,1)
         intlinks(2,1)=jord(2,1)
         do ll=2,noperm
            do l3=1,4
! search all sublattices for the endmember constituent, ib, skipping wildcards
               if(elinks(l3,ll).gt.0) then
                  jb=phlista(lokph)%constitlist(elinks(l3,ll))
! Here is the endmember componenent, add the interaction to same sublattice
                  if(jb.eq.ib) goto 410
               endif
            enddo
            write(*,*)'3B Cannot find endmember element for premutation ',ll,ib
            gx%bmperr=4271; goto 1000
410         continue
            intlinks(1,ll)=l3
            mshift=(intlinks(1,ll)-intlinks(1,ll-1))*lshift
! we have to calculate the index of the intreraction component in yarr 
            intlinks(2,ll)=intlinks(2,ll-1)+mshift
!           write(*,422)'X',ll,l3,jord(1,1),mshift,intlinks(1,ll),intlinks(2,ll)
         enddo
! This is used to insert the second interaction (if any)
         level1=8
      endif
!----------
   case(24) ! A:B:C:D
      write(*,77)
77    format(' *** CONGRATULATIONS, '/&
           '     You may be the first to enter a parameter like this!!!')
      intperm(1)=1
      intperm(2)=noperm
      l2=jord(1,1)
! species number in endmember of interacting sublattice
      ib=phlista(lokph)%constitlist(elinks(l2,1))
      intlinks(1,1)=l2
      intlinks(2,1)=jord(2,1)
      do ll=2,24
         do l3=1,4
            jb=phlista(lokph)%constitlist(elinks(l3,ll))
            if(jb.eq.ib) goto 420
!            write(*,419)'3B elinks,ib: ',ll,l3,ib,jb,elinks(l3,ll)
!419         format(a,2i4,2x,3i4)
         enddo
         write(*,*)'3B Cannot find endmember element for premutation ',ll,ib
         gx%bmperr=4271; goto 1000
420      continue
         intlinks(1,ll)=l3
         mshift=(intlinks(1,ll)-intlinks(1,ll-1))*lshift
         intlinks(2,ll)=intlinks(2,ll-1)+mshift
!         write(*,422)'Y',ll,l3,jord(1,1),mshift,intlinks(1,ll),intlinks(2,ll)
422      format('3B option F spec ',a,': ',3i3,2x,i7,2x,2i7)
      enddo
! level1=9 means not implemented
      level1=9
   end select
500 continue
   if(nint.eq.1) goto 900
!================================================================
! 2nd level interaction permutations
!   write(*,*)'3B First level interaction type: ',level1
!   write(*,502)'3B elinks and jord: ',elal,((jord(i,j),i=1,2),j=1,2)
501 format(a,2(2i4,2x))
502 format(a,4(i4),' : ',2(2i4,2x))
!
! The simplest 2nd level interaction is in the same sublattice as first
   if(jord(1,2).eq.jord(1,1)) then
! AXY:B:C:D where X and Y are two different constituents (not A) and B, C, D
! can be any constituents.  There are no new permutations, just add Y
!      write(*,*)'3B shortcut'
      intperm(3)=1
      intperm(4)=1
! intperm(4+intperm(3)) should be total number of permutations!!
! intperm(2) is number of endmeber+first interaction permutations
      intperm(5)=2*intperm(2)
      nz=intperm(2)
      loksp=phlista(lokph)%constitlist(jord(2,2))
      isp=splista(loksp)%alphaindex
      do np=1,intperm(2)
         intlinks(1,nz+np)=intlinks(1,np)
         call findconst(lokph,intlinks(1,np),isp,intlinks(2,nz+np))
         if(gx%bmperr.ne.0) goto 1000
      enddo
! for debug output
      goto 900
   endif
!-----------------------------------------------------------
   select case(level1)
   case default !error
      write(*,*)'3B Unknown case for permutations on level 1: ',level1
      gx%bmperr=4272
!-----------------------------------------------------------
   case(1) ! AXY:A:A:A or AX:AX:A:A or AX:AY:A:A
      call fccip2A(lokph,jord,intperm,intlinks)
      if(gx%bmperr.ne.0) goto 1000
!-----------------------------------------------------------
   case(2) ! AXY:A:A:B or AX:AY:A:B or AX:A:A:BY
!      write(*,*)'3B case 2: ',jord(1,2),jord(2,2)
      if(jord(1,2).eq.4) then
! AX:A:A:BY, there should be 12 permutations, no new on second level
         intperm(3)=1
         intperm(4)=1
         intperm(5)=12
         nz=intperm(2)
         loksp=phlista(lokph)%constitlist(jord(2,2))
         isp=splista(loksp)%alphaindex
         do np=1,4
! sublattice for B the same for 3 permutations
            do nq=1,3
               nz=nz+1
               intlinks(1,nz)=5-np
               call findconst(lokph,5-np,isp,intlinks(2,nz))
               if(gx%bmperr.ne.0) goto 1000
            enddo
         enddo
      else
! AX:AY:A:B
         call fccip2B(1,lokph,lshift,jord,intperm,intlinks)
         if(gx%bmperr.ne.0) goto 1000
      endif
!-----------------------------------------------------------
   case(3) ! A:A:A:BXY
! never here as taken care by shortcut above ??
      if(jord(1,2).ne.jord(1,1)) then
!         write(*,*)'3B Thinking error, restructure!'
         gx%bmperr=4273; goto 1000
      endif
!-----------------------------------------------------------
   case(4) ! A:BXY:B:B or A:BX:BY:B; no AY:BX:B:B as that would be case 5
! A:BX:BY:B
      call fccip2B(2,lokph,lshift,jord,intperm,intlinks)
      if(gx%bmperr.ne.0) goto 1000
!-----------------------------------------------------------
   case(5) ! AX:BY:B:B
! This parameter has just 4 endmember permutations.  On this level 3 more
! AX:B:B:B  AX:BY:B:B AX:B:BY:B AX:B:B:BY
! B:AX:B:B  B:AX:BY:B B:AX:B:BY BY:AX:B:B etc
      intperm(3)=1
      intperm(4)=3
      intperm(5)=12
      loksp=phlista(lokph)%constitlist(jord(2,2))
      isp=splista(loksp)%alphaindex
      nz=intperm(2)
      do np=1,4
         nll=intlinks(1,np)
         do ip=1,3
            nz=nz+1
            nll=nll+1
            if(nll.gt.4) nll=1
            intlinks(1,nz)=nll
            call findconst(lokph,nll,isp,intlinks(2,nz))
            if(gx%bmperr.ne.0) goto 1000
         enddo
      enddo
!      endif
!-----------------------------------------------------------
! This is the important the BINARY reciprocal excess parameter
   case(6) ! AX:A:B:B or A:A:BX:B, 6 endmem and 2 level 1 permutations = 12
! AX:A:B:B: AX:AX:B:B: 1; 0 totally 6 permutations
! AX:A:B:B: AX:AY:B:B and AY:AX:B:B; 2 additional permutations, totally 24
      loksp=phlista(lokph)%constitlist(jord(2,2))
      jsp=splista(loksp)%alphaindex
      if(abs(jord(1,2)-jord(1,1)).gt.1) then
! level 2 interaction with another endmember constituent than level 1
! AX:A:BY:B; 2 additional permutations, totally 24
! The endmember permutations will put element B in sublattices:
! 3,4; 2,4; 2,3; 1,3; 1,2; 1,4; If that changes this must be changed too ...
         intperm(3)=1
         intperm(4)=2
         intperm(5)=24
         nz=intperm(2)
         nl1=3
         nl2=4
         do ip=1,6
            nz=nz+1
            intlinks(1,nz)=nl1
            call findconst(lokph,nl1,jsp,intlinks(2,nz))
            if(gx%bmperr.ne.0) goto 1000
            nz=nz+1
            intlinks(1,nz)=nl2
            call findconst(lokph,nl2,jsp,intlinks(2,nz))
            if(gx%bmperr.ne.0) goto 1000
            nz=nz+1
            intlinks(1,nz)=nl1
            call findconst(lokph,nl1,jsp,intlinks(2,nz))
            if(gx%bmperr.ne.0) goto 1000
            nz=nz+1
            intlinks(1,nz)=nl2
            call findconst(lokph,nl2,jsp,intlinks(2,nz))
            if(gx%bmperr.ne.0) goto 1000
            select case(nl1)
            case default
!               write(*,*)'3B Error in fccpermut, case(lavel1=6), case(nl1)'
               gx%bmperr=4274; goto 1000
            case(1) ! change nl2 to 2 or 4, nl1 should be 1
               if(nl2.eq.2) nl2=4 
               if(nl2.eq.3) nl2=2
            case(2) ! change nl2 to 3
               if(nl2.eq.3) then
                  nl1=1
                  nl2=3
               else
                  nl2=3
               endif
            case(3) ! change nl1 to 2
               nl1=2
            end select
         enddo
      else
! interaction with same endmember element in 2 different sublattices
!         write(*,*)'3B smart?'
         loksp=phlista(lokph)%constitlist(jord(2,1))
         isp=splista(loksp)%alphaindex
         if(isp.eq.jsp) then
! AX:AX:B:B or A:A:BX:BX, there are 12 permutations of AX:A:B:B on level 1
! but there are only 6 second level interactions
! The endmember permutations will put element A in sublattices:
! 1,2; 1,3; 1,4; 2,4; 3,4; 2,3;  and element B in sublattices:
! 3,4; 2,4; 2,3; 1,3; 1,2; 1,4; 
            intperm(3)=2
            intperm(4)=1
            intperm(5)=0
            intperm(6)=6
            nz=intperm(2)
            if(jord(1,1).eq.1) then
               nll=2
            else
               nll=4
            endif
            odd=1
            do np=1,12
               odd=1-odd
               do jp=1,intperm(4+odd)
! this loop is done 1 or 0 times twice; nll=2,3,4; 4,4,3 // 4,4,3; 3,2,4
                  nz=nz+1
                  intlinks(1,nz)=nll
                  call findconst(lokph,nll,jsp,intlinks(2,nz))
                  if(gx%bmperr.ne.0) goto 1000
! nz=  13,14,15,16,17,18,19
! nll=  2, 3, 4, 4, 4, 3, - if jord(1,1)=1
! nll=  4, 4, 3, 3, 2, 4, - if jord(1,1)=2
                  select case(nz)
                  case default
                     write(*,*)'3B Error in fccpermut, case(lavel1=6), nz=',nz
                     gx%bmperr=4274; goto 1000
                  case(13) ! change nll to 3 if 2, else same
                     if(nll.eq.2) nll=3  ! 3 or same
                  case(14)
! the if ..,
!                  if(nll.eq.4) then
!                     nll=3
!                  else
!                     nll=4
!                  endif
! is same as nll=7-nll
                     nll=7-nll
                  case(15,18) ! no change!!
                     continue
                  case(16)
                     if(nll.eq.3) nll=2
                  case(17)
                     if(nll.eq.4) nll=3
                     if(nll.eq.2) nll=4
                  end select
               enddo
            enddo
! if the case and loops above works they are smart and easy to understand ???
         else
! AX:AY:B:B or A:A:BX:BY
! In this case we have the sume number of level2 permutations as level1
! Just add an interaction on the other sublattice with same endmember
! The endmember permutations will put element A in sublattices:
! 1,2; 1,3; 1,4; 2,4; 3,4; 2,3;  and element B in sublattices:
! 3,4; 2,4; 2,3; 1,3; 1,2; 1,4; 
! The first interaction will be with the first of the sublattices, the
! second in the second, just switch
            intperm(3)=1
            intperm(4)=1
            intperm(5)=intperm(2)
            nz=intperm(2)
            do np=1,6
! Here AX:AY:B:B and AY:AX:B:B
               nz=nz+1
               nll=intlinks(1,nz-11)
               nl2=intlinks(1,nz-12)
               intlinks(1,nz)=nll
!               write(*,73)'3B loop 6B: ',np,nll,nl2,nz
73             format(a,10i4)
               call findconst(lokph,nll,jsp,intlinks(2,nz))
               if(gx%bmperr.ne.0) goto 1000
! set the second interaction in sublattice with level 1 interaction
               nz=nz+1
               intlinks(1,nz)=nl2
               call findconst(lokph,nl2,jsp,intlinks(2,nz))
               if(gx%bmperr.ne.0) goto 1000
            enddo
! if the case and loops above works they are smart and easy to understand ???
         endif
      endif
!-----------------------------------------------------------
! Maybe this can wait a little ...
   case(7) ! AX:A:B:C or A:BX:B:C or A:B:CX:C
      write(*,*)'3B FCC permutation not yet implemented 7'
      gx%bmperr=4275
!-----------------------------------------------------------
! Maybe this can wait a little ... NO
! trying to understand what I did 3 years ago ....
! Parameter is actually a reciprocal one ... A:A:BX:CY
   case(8) ! A:A:BX:C or similar, 12 endmember permutations
!      write(*,*)'3B noperm, intperm(1..2): ',noperm,intperm(1),intperm(2)
!      do mint=1,noperm
!         write(*,661)mint,(elinks(ls,mint),ls=1,4)
!      enddo
661   format('3B em permutation: ',i4,(i6,3i4))
! permutations: 12
! endmember  1st order    2nd order
! A:A:B:C    A:A:BX:C     A:A:BX:CY
! A:A:C:B    A:A:C:BX     A:A:CY:BX
! A:C:A:B    A:C:A:BX     A:CY:A:BX
! A:C:B:A    A:C:BX:A     A:CY:BX:A
! A:B:C:A    A:BX:C:A     A:BX;CY:A
! A:B:A:C etc
! B:A:A:C
! B:A:C:A
! B:C:A:A
! C:B:A:A
! C:A:B:A
! C:A:A:B 
! The good news: there are no new permutations!!
      intperm(3)=1
      intperm(4)=1
      intperm(5)=12
      nz=intperm(2)
!      loksp=phlista(lokph)%constitlist(jord(2,2))
!      isp=splista(loksp)%alphaindex
      loksp=phlista(lokph)%constitlist(jord(2,2))
      isp2=splista(loksp)%alphaindex
! jord(2,*) are constituent indices, must be converted to species
!      write(*,*)'3B jord: ',jord(1,1),jord(2,1),jord(1,2),jord(2,2)
! B moves as 3, 4, 4, 3, 2, 2, 1, 1, 1, 2, 3, 4
! C moves as 4, 3, 2, 2, 3, 4, 4, 3, 2, 1, 1, 1
! do it the hard way ...
      nz=nz+1
      intlinks(1,nz)=4
      call findconst(lokph,intlinks(1,nz),isp2,intlinks(2,nz))
      if(gx%bmperr.ne.0) goto 1000
      nz=nz+1
      intlinks(1,nz)=3
      call findconst(lokph,intlinks(1,nz),isp2,intlinks(2,nz))
      if(gx%bmperr.ne.0) goto 1000
      nz=nz+1
      intlinks(1,nz)=2
      call findconst(lokph,intlinks(1,nz),isp2,intlinks(2,nz))
      if(gx%bmperr.ne.0) goto 1000
      nz=nz+1
      intlinks(1,nz)=2
      call findconst(lokph,intlinks(1,nz),isp2,intlinks(2,nz))
      if(gx%bmperr.ne.0) goto 1000
      nz=nz+1
      intlinks(1,nz)=3
      call findconst(lokph,intlinks(1,nz),isp2,intlinks(2,nz))
      if(gx%bmperr.ne.0) goto 1000
      nz=nz+1
      intlinks(1,nz)=4
      call findconst(lokph,intlinks(1,nz),isp2,intlinks(2,nz))
      if(gx%bmperr.ne.0) goto 1000
!
      nz=nz+1
      intlinks(1,nz)=4
      call findconst(lokph,intlinks(1,nz),isp2,intlinks(2,nz))
      if(gx%bmperr.ne.0) goto 1000
      nz=nz+1
      intlinks(1,nz)=3
      call findconst(lokph,intlinks(1,nz),isp2,intlinks(2,nz))
      if(gx%bmperr.ne.0) goto 1000
      nz=nz+1
      intlinks(1,nz)=2
      call findconst(lokph,intlinks(1,nz),isp2,intlinks(2,nz))
      if(gx%bmperr.ne.0) goto 1000
      nz=nz+1
      intlinks(1,nz)=1
      call findconst(lokph,intlinks(1,nz),isp2,intlinks(2,nz))
      if(gx%bmperr.ne.0) goto 1000
      nz=nz+1
      intlinks(1,nz)=1
      call findconst(lokph,intlinks(1,nz),isp2,intlinks(2,nz))
      if(gx%bmperr.ne.0) goto 1000
      nz=nz+1
      intlinks(1,nz)=1
      call findconst(lokph,intlinks(1,nz),isp2,intlinks(2,nz))
      if(gx%bmperr.ne.0) goto 1000
! Code below is just to check the constituents are correctly sorted
! NOTE jord(2,*) is phase constituent index, not species index
      pch='G('//trim(phlista(lokph)%name)//','
      ip=len_trim(pch)+1
      mint=1
      do ls=1,4
         if(elal(ls).lt.0) then
            pch(ip:)='*:'
         else
            pch(ip:)=trim(splista(species(elal(ls)))%symbol)//':'
         endif
         ip=len_trim(pch)+1
         if(mint.le.nint .and. jord(1,mint).eq.ls) then
            loksp=phlista(lokph)%constitlist(jord(2,mint))
            isp=splista(loksp)%alphaindex
!         write(*,*)'3B test 1: ',mint,jord(1,mint),jord(2,mint),isp
!         write(*,*)'3B test 2: ',species(jord(2,mint))
            pch(ip-1:)=','//trim(splista(species(isp))%symbol)//':'
            ip=len_trim(pch)+1
            mint=mint+1
         endif
      enddo
!
      pch(ip-1:)=';0)'
!      write(*,503)trim(pch)
503   format(/'3B *** This parameter ',a,' just implemented 8')
!   write(*,*)'3B FCC permutation not yet implemented 8'
!      gx%bmperr=4275
!-----------------------------------------------------------
! Maybe this can wait a little ...
   case(9) ! AX:B:C:D or similar
      write(*,*)'3B FCC permutation not yet implemented 9'
      gx%bmperr=4275
   end select
!-----------------------------------------------------------
! done permutations of interactions
!   write(*,510)'3B 510: ',(intperm(j),j=1,7)
510 format(a,10i4)
!------- debug output of first level interaction permutations
900 continue
! to skip remove comment on next line
! goto 1000
   if(nint.eq.2) then
!      write(*,905)'3B Permutations of endmem and intlevel 1: ',noperm,&
!           intperm(1),intperm(2)
!      write(*,905)'3B Permutations of intlevel 2: ',intperm(3),&
!           (intperm(3+i),i=1,intperm(3))
905   format(a,i5,2x,10i4)
   endif
! these are the base pointers to first and second level permutations
   iqq1=0
   iqq2=intperm(2)+1
   inz=0
   emdmem: do np=1,noperm
! for each endmember permutation there are intperm(1) level 1 permutations
      intlev1: do niqq1=1,intperm(1)
         iqq1=iqq1+1
         if(nint.eq.2) then
            level2=1
            if(intperm(3).eq.1) then
! there is a fixed number of 2nd level permutations
               level2perm=intperm(4)
            else
! the number of 2nd level interaction varies with the first level, it can be 0
               level2perm=intperm(3+niqq1)
               if(level2perm.eq.0) cycle intlev1
            endif
         else
! no 2nd level interaction
            iqq2=0
         endif
910      continue
         carr=' '
         ib=1
         subl: do ll=1,nsl
! endmember constituent, can be wildcard
            loksp=elinks(ll,np)
            if(loksp.gt.0) then
               loksp=phlista(lokph)%constitlist(loksp)
               lsp=len_trim(splista(loksp)%symbol)
               carr(ib:)=splista(loksp)%symbol(1:lsp)
               ib=ib+lsp
            else
               carr(ib:ib)='*'
               ib=ib+1
            endif
920         continue
            if(intlinks(1,iqq1).eq.ll) then
! level 1 interaction constituent
! NOTE: For error checks output of intlinks is more important than the
! constituent name in carr as the link also indicates the sublattice!!!
!               if(nint.eq.2) &
!                    write(*,922)1,iqq1,intlinks(1,iqq1),intlinks(2,iqq1)
922            format('3B intlinks: ',2i5,2x,2i5,2x,3i5)
               loksp=phlista(lokph)%constitlist(intlinks(2,iqq1))
               lsp=len_trim(splista(loksp)%symbol)
               carr(ib:)=','//splista(loksp)%symbol(1:lsp)
               ib=ib+lsp+1
            endif
            if(iqq2.gt.0) then
               if(intlinks(1,iqq2).eq.ll) then
! level 2 interaction constituent
! NOTE: For error checks output of intlinks is more important than the
! constituent name in carr as the link also indicates the sublattice!!!
!                write(*,922)2,iqq2,intlinks(1,iqq2),intlinks(2,iqq2),jord(2,2)
                  loksp=phlista(lokph)%constitlist(intlinks(2,iqq2))
                  lsp=len_trim(splista(loksp)%symbol)
                  carr(ib:)=','//splista(loksp)%symbol(1:lsp)
                  ib=ib+lsp+1
               endif
            endif
            if(ll.lt.nsl) then
               carr(ib:)=': '
               ib=ib+2
            endif
         enddo subl
         inz=inz+1
!         write(*,925)inz,carr(1:len_trim(carr))
925      format('3B inter perm ',i3,': ',a)
         if(iqq2.gt.0) then
! there are level2perm number of 2nd order permutations
            level2=level2+1
            iqq2=iqq2+1
            if(level2.le.level2perm) goto 910
         endif
      enddo intlev1
   enddo emdmem
!------- debug output end
1000 continue
   return
 end subroutine fccpermuts

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine fccip2A
!\begin{verbatim} %-
 subroutine fccip2A(lokph,jord,intperm,intlinks)
! 2nd level interaction permutations for fcc
   implicit none
   integer, dimension(*) :: intperm
   integer, dimension(2,*) :: jord,intlinks
   integer lokph
!\end{verbatim} %+
   integer loksp,isp,jsp,ij,nll,ll,iqq,nz,ik
! AX:A:A:A, 2nd level can be AXY:A:A:A, AX:AX:A:A or AX:AY:A:A
   loksp=phlista(lokph)%constitlist(jord(2,2))
   isp=splista(loksp)%alphaindex
!   write(*,2)'3B fccip2A1: ',((jord(i,j),i=1,2),j=1,2)
!2  format(a,2(2i3,2x))
! 2nd level interaction in another sublattice, AX:AX:A:A or AX:AY:A:A
   loksp=phlista(lokph)%constitlist(jord(2,1))
   jsp=splista(loksp)%alphaindex
!      write(*,*)'3B fccip2A2: ',isp,jsp
   if(isp.eq.jsp) then
! 2nd level interacting constituent same as first level constituent:
! Level 1:  Level2:
! AX:A:A:A; AX:AX:A:A; AX:A:AX:A; AX:A:A:AX      3 permutations
! A:AX:A:A; A:AX:AX:A; A:AX:A:AX                 2 permutations
! A:A:AX:A; A:A:AX:AX                            1 permutations
! A:A:A:AX; none                                 0 permutations
!         write(*,*)'3B same interaction constituent in different sublattices'
      intperm(3)=4
      intperm(4)=3
      intperm(5)=2
      intperm(6)=1
      intperm(7)=0
      intperm(8)=24
      iqq=intperm(2)
      do ij=1,3
! loop only to 3 as there is no 2nd level permutation for ij=4
         nll=intlinks(1,ij)
         do ll=1,intperm(3+ij)
            iqq=iqq+1
            nll=nll+1
            intlinks(1,iqq)=nll
            if(nll.gt.4) then
!               write(*,*)'3B Error in 2nd level interaction of AX:AX:A:A'
               gx%bmperr=4276; goto 1000
            endif
            call findconst(lokph,intlinks(1,iqq),isp,intlinks(2,iqq))
            if(gx%bmperr.ne.0) goto 1000
!               write(*,76)'3B loop:',ij,nll,iqq,intlinks(1,iqq),intlinks(2,iqq)
76             format(a,3i3,2x,2i4)
         enddo
      enddo
! debug output
!         nc=0
!         nc1=0
!         nc2=intperm(2)
!         do lj=1,4
!            do ljj=1,intperm(3+lj)
!               nc=nc+1
!               nc1=nc1+1
!               nc2=nc2+1
!               write(*,77)nc,lj,ljj,&
!                    (intlinks(i,nc1),i=1,2),(intlinks(i,nc2),i=1,2)
77             format('3B AX:AX:A:A: ',i3,2x,2i3,2x,2(2i4,2x))
!            enddo
!         enddo
   else
! If 2nd level interacting element different
! Level 1:  Level2:
! AX:A:A:A; AX:AY:A:A; AX:A:AY:A; AX:A:A:AY      3 permutations
! A:AX:A:A; AY:AX:A:A; A:AX:AY:A; A:AX:A:AY      3 permutations
! A:A:AX:A; AY:A:AX:A; A:AY:AX:A; A:A:AX:AY      3 permutations
! A:A:A:AX; AY:A:A:AX; A:AY:A:AX; A:A:AY:AX      3 permutations
!     write(*,*)'3B different interaction constituent in different sublattices'
      intperm(3)=1
      intperm(4)=3
      intperm(5)=12
      nz=intperm(2)
      do ik=1,4
! Note that these permutations include AY:AX:A:A linked from AX:A:A:A
! A first level interaction AY:A:A:A is stored in another interaction record
! with no link to this 2nd level interaction.
         nll=intlinks(1,ik)
         do ll=1,3
            nll=nll+1
            if(nll.gt.4) nll=1
            nz=nz+1
            intlinks(1,nz)=nll
            call findconst(lokph,nll,isp,intlinks(2,nz))
            if(gx%bmperr.ne.0) goto 1000
!               write(*,88)nz,ik,ll,intlinks(1,nz),intlinks(2,nz)
88          format('3B loop: ',3i3,2x,2i5)
         enddo
      enddo
   endif
1000 continue
   return
 end subroutine fccip2A

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine fccip2B
!\begin{verbatim} %-
 subroutine fccip2B(lq,lokph,lshift,jord,intperm,intlinks)
! 2nd level interaction permutations for fcc
   implicit none
   integer lq,lokph,lshift
   integer, dimension(*) :: intperm
   integer, dimension(2,*) :: jord,intlinks
!\end{verbatim} %+
   integer loksp,isp,jsp,ny,nz,mp,isub2,nll,ip,np
! lq=1 means AX:AY:A:B or AX:AX:A:B
! lq=2 means A:BX:BY:B or A:BX:BX:B
! This parameter has 4 endmember permuts each with 3 permuts on level 1
! if X is same as Y only 2; 1; 0
   loksp=phlista(lokph)%constitlist(jord(2,1))
   isp=splista(loksp)%alphaindex
   loksp=phlista(lokph)%constitlist(jord(2,2))
   jsp=splista(loksp)%alphaindex
!   write(*,*)'3B fccip2B3: ',isp,jsp
   if(isp.eq.jsp) then
! Endmember  Level 1    Level 2   2; 1; 0;
! A:A:A:B    AX:A:A:B   AX:AX:A:B  AX:A:AX:B
!            A:AX:A:B   A:AX:AX:B
!            A:A:AX:B   none
! A:A:B:A    AX:A:B:A   AX:AX:B:A  AX:A:B:AX
!            A:AX:B:A   A:AX:B:AX
!            A:A:B:AX   none
! A:B:A:A    AX:B:A:A   AX:B:AX:A  AX:B:A:AX
!            A:B:AX:A   A:B:AX:AX
!            A:B:A:AX   none
! B:A:A:A    B:AX:A:A   B:AX:AX:A  B:AX:A:AX
!            B:A:AX:A   B:A:AX:AX
!            B:A:A:AX   none
! or the same for endmember A:B:B:B
      intperm(3)=3
      intperm(4)=2
      intperm(5)=1
      intperm(6)=0
      intperm(7)=intperm(2)
      ny=0
      nz=intperm(2)
      mp=3
! these loops are frustratingly messy .... but they seem to work ...
      nploop: do np=1,intperm(2)
         mp=mp+1
         if(lq.eq.1) then
! isub2 is the endmember sublattice occupied by the "different" constituent
!            isub2=(20-np)/4
            isub2=(15-np)/3
         else
!            isub2=(3+np)/4
            isub2=(2+np)/3
         endif
! nll is the sublattice with 1st level interaction
         ny=ny+1
         nll=intlinks(1,ny)
! np           = 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12
! mp           = 4, 5, 6, 4, 5, 6, 4, ...
! intperm(mp)  = 2, 1, 0, 2, 1, 0, 2, 1, 0,  2,  1,  0  
         do ip=1,intperm(mp)
            nll=nll+1
            if(nll.eq.isub2) nll=nll+1
            nz=nz+1
            intlinks(1,nz)=nll
!            write(*,13)'3B AX:AX:A:B: ',np,mp,ip,isub2,nz,nll,jsp
13          format(a,4i3,2x,i3,2i5)
            call findconst(lokph,nll,jsp,intlinks(2,nz))
            if(gx%bmperr.ne.0) goto 1000
         enddo
         if(mod(np,3).eq.0) mp=3
      enddo nploop
   else
! Endmember  Level 1    Level 2   2;
! A:A:A:B    AX:A:A:B   AX:AY:A:B  AX:A:AY:B
!            A:AX:A:B   A:AX:AY:B  AY:AX:A:B
!            A:A:AX:B   AY:A:AX:B  A:AY:AX:B
! A:A:B:A    AX:A:B:A   AX:AY:B:A  AX:A:B:AY etc
! There are 2 additional permutations for each of the 12 existing, the problem
! is mainly to know in which sublattice to add the interaction
      intperm(3)=1
      intperm(4)=2
      intperm(5)=2*intperm(2)
      ny=0
      nz=intperm(2)
      do np=1,intperm(2)
         if(lq.eq.1) then
! isub2 is the endmember sublattice occupied by the "different" constituent
            isub2=(15-np)/3
         else
! isub2 should be 1 for np=1..4, 2 for np=4..7 etc
            isub2=(np+2)/3
         endif
! nll is the sublattice with 1st level interaction
         ny=ny+1
         nll=intlinks(1,ny)
         do ip=1,2
! set 2nd interaction in sublattice after first interaction.  If that
! sublattice is >4 set it in first.  If the endmember is the single other
! constituent set it in next.  If that is >4 set it in first
            nll=nll+1
            if(nll.gt.4) nll=1
            if(nll.eq.isub2) nll=nll+1
            if(nll.gt.4) nll=1
            nz=nz+1
            intlinks(1,nz)=nll
!            write(*,13)'3B AX:AY:A:B: ',np,ip,0,isub2,nz,nll,jsp
            call findconst(lokph,nll,jsp,intlinks(2,nz))
            if(gx%bmperr.ne.0) goto 1000
         enddo
      enddo
   endif
1000 continue
   return
 end subroutine fccip2B

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine fccint31
!\begin{verbatim} %-
 subroutine fccint31(jord,lshift,intperm,intlinks)
! 1st level interaction in sublattice l1 with endmember A:A:A:B or A:B:B:B
! set the sublattice and link to constituent for each endmember permutation
! 1st permutation of endmember: AX:A:A:B; A:AX:A:B; A:A:AX;B  4      0 1 2
! 2nd permutation of endmember: AX:A:B:A; A:AX:B:A; A:A:B:AX  3      0 1 3
! 3rd permutation of endmember: AX:B:A:A; A:B:AX:A; A:B:A:AX  3      0 2 3
! 4th permutation of endmember: B:AX:A:A; B:A:AX:A; B:A:A:AX  1 or   1 2 3
! 1st permutation of endmember: A:BX:B:B; A:B:BX:B; A:B:B:BX  4      0 1 2
! 2nd permutation of endmember: BX:A:B:B; B:A:BX:B; B:A:B:BX  1 etc -1 1 2
! 3rd -1 0 2 ; -1 0 1
! suck
   implicit none
   integer lshift
   integer, dimension(2,*) :: jord,intlinks
   integer, dimension(*) :: intperm
!\end{verbatim} %+
   integer l2,shift0,shift1,shift2,clink,idis,np
!
   intperm(1)=3
   intperm(2)=12
   l2=jord(1,1)
   clink=jord(2,1)
   idis=0
   shift0=0
   shift1=1
   shift2=2
   do np=1,4
      intlinks(1,idis+1)=l2+shift0
      intlinks(2,idis+1)=clink+shift0*lshift
      intlinks(1,idis+2)=l2+shift1
      intlinks(2,idis+2)=clink+shift1*lshift
      intlinks(1,idis+3)=l2+shift2
      intlinks(2,idis+3)=clink+shift2*lshift
      idis=idis+3
      subl: if(l2.eq.1) then
         if(np.eq.1) then
            shift2=3
         elseif(np.eq.2) then
            shift1=2
         elseif(np.eq.3) then
            shift0=1
         endif
      else
         if(np.eq.1) then
            shift0=-1
         elseif(np.eq.2) then
            shift1=0
         else
            shift2=1
         endif
      endif subl
   enddo
1000 return
 end subroutine fccint31

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine fccint22
!\begin{verbatim} %-
 subroutine fccint22(jord,lshift,intperm,intlinks)
! 1st level for endmember A:A:B:B with interaction in sublattice jord(1,1) 
! 6 permutations of endmember, 2 permutations of interactions, 12 in total
! 1st endmemperm: AX:A:B:B; A:AX:B:B      0  1
! 2nd endmemperm: AX:B:A:B; A:B:AX:B      0  2
! 3rd endmemperm: AX:B:B:A; A:B:B:AX      0  3
! 4th endmemperm: B:AX:B:A; B:A:B:AX      1  3
! 5th endmemperm: B:B:AX:A; B:B:A:AX      2  3
! 6th endmemperm: B:AX:A:B; B:A:AX:B or   1  2
! 1th endmemperm: A:A:BX:B; A:A:B:BX      0  1
! 2nd endmemperm: A:BX:A:B; A:B:A:BX     -1  1
! 3rd endmemperm: A:BX:B:A; A:B:BX:A     -1  0
! 4th endmemperm: BX:A:B:A; B:A:BX:A     -2  0
! 5th endmemperm: BX:B:A:A; B:BX:A:A     -2 -1
! 6th endmemperm: BX:A:A:B; B:A:A:BX     -2  1
   implicit none
   integer lshift
   integer, dimension(2,*) :: jord,intlinks
   integer, dimension(*) :: intperm
!\end{verbatim} %+
   integer shift0,shift1,l2,clink,idis,np
!
   intperm(1)=2
   intperm(2)=12
   l2=jord(1,1)
   clink=jord(2,1)
   idis=0
   shift0=0
   shift1=1
   do np=1,6
      intlinks(1,idis+1)=l2+shift0
      intlinks(2,idis+1)=clink+shift0*lshift
      intlinks(1,idis+2)=l2+shift1
      intlinks(2,idis+2)=clink+shift1*lshift
      idis=idis+2
      subl: if(l2.eq.1) then
         select case(np)
         case default
            write(*,*)'3B Case error in fccint22: ',np
         case(1) !A:B:A:B is next endmember
            shift1=2
         case(2) !A:B:B:A
            shift1=3
         case(3) !B:A:B:A
            shift0=1
         case(4) !B:B:A:A
            shift0=2
         case(5) !B:A:A:B
            shift0=1
            shift1=2
         case(6) ! no more
         end select
      else
         select case(np)
         case default
            write(*,*)'3B Case error in fccint22: ',np
         case(1) !A:B:A:B is next endmember
            shift0=-1
         case(2) !A:B:B:A
            shift1=0
         case(3) !B:A:B:A
            shift0=-2
         case(4) !B:B:A:A
            shift1=-1
         case(5) !B:A:A:B
            shift1=1
         case(6) ! no more
         end select
      endif subl
   enddo
1000 continue
   return
 end subroutine fccint22

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine fccint211
!\begin{verbatim} %-
 subroutine fccint211(a211,jord,lshift,intperm,intlinks)
! 1st level interaction in sublattice l1 with endmember like A:A:B:C
! 12 endmember permutations of AABC; ABBC; or ABCC
! 2 interaction permutations for each, 24 in total
   implicit none
   integer a211,lshift
   integer, dimension(2,*) :: jord,intlinks
   integer, dimension(*) :: intperm
!\end{verbatim} %+
   integer l2,clink,idis,shift0,shift1,np
   intperm(1)=2
   intperm(2)=24
   l2=jord(1,1)
   if(l2.ne.a211) then
!      write(*,*)'3B Error calling fccint211',a211,l2
      gx%bmperr=4276; goto 1000
   endif
   clink=jord(2,1)
   idis=0
   shift0=0
   shift1=1
! endmemeber A:A:B:C; first permutation interactions: AX:A:B:C; A:AX:B:C
! endmemeber A:B:B:C; first permutation interactions: A:BX:B:C; A;B:BX:C
! endmemeber A:B:C:C; first permutation interactions: A:B:CX:C; A:B:C:CX
   do np=1,12
      intlinks(1,idis+1)=l2+shift0
      intlinks(2,idis+1)=clink+shift0*lshift
      intlinks(1,idis+2)=l2+shift1
      intlinks(2,idis+2)=clink+shift1*lshift
      idis=idis+2
      subl: if(l2.eq.1) then
! endmember A:A:B:C
         select case(np)
         case default
            write(*,*)'3B Case error in fccint211: ',np,a211
         case(1) !A:A:C:B is next endmember 
            continue
         case(2) !A:C:A:B
            shift1=2
         case(3) !A:C:B:A
            shift1=3
         case(4) !A:B:C:A
            continue
         case(5) !A:B:A:C
            shift1=2
         case(6) !B:A:A:C
            shift0=1
         case(7) !B:A:C:A
            shift1=3
         case(8) !B:C:A:A
            shift0=2
         case(9) !C:B:A:A
            continue
         case(10) !C:A:B:A
            shift0=1
         case(11) !C:A:A:B
            shift1=2
         case(12) ! no more
         end select
      elseif(l2.eq.2) then
! endmember A:B:B:C
         select case(np)
         case default
            write(*,*)'3B Case error in fccint211: ',np,a211
         case(1) !A:B:C:B is next endmember
            shift1=2
         case(2) !C:B:A;B
            continue
         case(3) !C:B:B:A
            shift1=1
         case(4) !B:B:C:A
            shift0=-1
            shift1=0
         case(5) !B:B:A:C
            continue
         case(6) !B:A:B:C
            shift1=1
         case(7) !B:A:C:B
            shift1=2
         case(8) !C:A:B:B
            shift0=1
         case(9) !A:C:B:B
            continue
         case(10) !B:C:A:B
            shift0=-1
         case(11) !B:C:B:A
            shift1=1
         case(12) ! no more
         end select
      else
! endmember A:B:C:C
         select case(np)
         case default
            write(*,*)'3B Case error in fccint211: ',np,a211
         case(1) !A:C:B:C is next endmember
            shift0=-1
         case(2) !C:A:B:C
            shift1=0
         case(3) !C:B:A:C
            shift0=-2
         case(4) !B:C:A:C
            shift1=-1
         case(5) !B:A:C:C
            shift1=1
         case(6) !B:C:C:A
            shift1=1
         case(7) !C:B:C:A
            shift1=1
         case(8) !C:C:B:A
            shift1=1
         case(9) !C:C:A:B
            shift1=1
         case(10) !C:A:C:B
            shift1=1
         case(11) !A:C:C:B
            shift1=1
         case(12) ! no more
         end select
      endif subl
   enddo
1000 continue
   return
 end subroutine fccint211

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine fccpe211
!\begin{verbatim} %-
 subroutine fccpe211(l1,elinks,nsl,lshift,iord)
! sets appropriate links to constituents for the 12 perumations of
! A:A:B:C (l1=1), A:B:B:C (l1=2) and A:B:C:C (l1=3)
   implicit none
   integer l1,nsl,lshift
   integer, dimension(nsl,*) :: elinks
   integer, dimension(*) :: iord
!\end{verbatim} %+
   integer odd,np,ll,ib
! l1=1; keep 1 and change 3o4 and 2o3 6 times; then change 1o2 and
! loop 2 times
! changing 3o4 and 2o3; then change 1o2 and loop 2 times changing 2o3
! and 3o4
! AABC; AACB; ACAB; ACBA; ABCA; ABAC; ! BAAC; BACA; BCAA; ! CBAA;
! CABA; CAAB;
! l1=2; keep 2 and change 3o4 and 1o3 6 times; then change 2o3 and
! loop 2 times
! changing 3o4 and 1o3; then change 
! ABBC; ABCB; CBAB; CBBA; BBCA; BBAC; ! BABC; BACB; CABB; ! ACBB;
! BCAB; BCBA;
! l1=3; keep 4 and change 2o3 and 1o2 6 times; then change
! ABCC; ACBC; CABC; CBAC; BCAC; BACC; !  
!   write(*,*)'3B fccpe211: ',l1
   odd=0
   loop12: do np=0,11
      do ll=1,nsl
         if(iord(ll).lt.0) iord(ll)=-99
         elinks(ll,np+1)=iord(ll)
      enddo
! note l1 and ll are different !!!
      if(l1.eq.1) then
! AABC. Keep constituent in sublattice 1 first 6 loops; then for 3 and 3
         if(np.eq.5) then
            ib=iord(1)+lshift
            iord(1)=iord(2)-lshift
            iord(2)=ib
            odd=1-odd
         elseif(np.eq.8) then
            ib=iord(1)+lshift
            iord(1)=iord(2)-lshift
            iord(2)=ib
            odd=1-odd
         elseif(odd.eq.0) then
            ib=iord(3)+lshift
            iord(3)=iord(4)-lshift
            iord(4)=ib
            odd=1-odd
         else
            ib=iord(2)+lshift
            iord(2)=iord(3)-lshift
            iord(3)=ib
            odd=1-odd
         endif
      elseif(l1.eq.2) then
! ABBC. Keep constituent in sublattice 2 for first 6; then for 3 and 3
         if(np.eq.5) then
            ib=iord(2)+lshift
            iord(2)=iord(3)-lshift
            iord(3)=ib
            odd=1-odd
         elseif(np.eq.8) then
            ib=iord(1)+lshift
            iord(1)=iord(2)-lshift
            iord(2)=ib
            odd=1-odd
         elseif(odd.eq.0) then
            ib=iord(3)+lshift
            iord(3)=iord(4)-lshift
            iord(4)=ib
            odd=1-odd
         else
            ib=iord(1)+2*lshift
            iord(1)=iord(3)-2*lshift
            iord(3)=ib
            odd=1-odd
         endif
      else
! ABCC. Keep constituent in sublattice 4 for first 6; then for 3 and 3
         if(np.eq.5) then
            ib=iord(2)+2*lshift
            iord(2)=iord(4)-2*lshift
            iord(4)=ib
         elseif(np.eq.8) then
            ib=iord(3)+lshift
            iord(3)=iord(4)-lshift
            iord(4)=ib
            odd=1-odd
         elseif(odd.eq.0) then
            ib=iord(2)+lshift
            iord(2)=iord(3)-lshift
            iord(3)=ib
            odd=1-odd
         else
            ib=iord(1)+lshift
            iord(1)=iord(2)-lshift
            iord(2)=ib
            odd=1-odd
         endif
      endif
   enddo loop12
1000 continue
   return
 end subroutine fccpe211

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine fccpe1111
!\begin{verbatim} %-
 subroutine fccpe1111(elinks,nsl,lshift,iord)
! sets appropriate links to 24 permutations when all 4 constituents different
! A:B:C:D
! The do loop keeps the same constituent in first sublattice 6 times, changing
! the other 3 sublattice, then changes the constituent in the first sublattice
! and goes on changing in the other 3 until all configurations done
   implicit none
   integer nsl,lshift
   integer, dimension(nsl,*) :: elinks
   integer, dimension(*) :: iord
!\end{verbatim}
   integer np,ll,odd,ib
! odd is either 0 or 1
   odd=1
   loop24: do np=0,23
      do ll=1,nsl
         if(iord(ll).lt.0) iord(ll)=-99
         elinks(ll,np+1)=iord(ll)
      enddo
! keep the same constituent in sublattice 1 for 6 endmembers, then shift
      if(np.eq.5) then
! shift 1 and 2, change odd
         ib=iord(2)-lshift
         iord(2)=iord(1)+lshift
         iord(1)=ib
         odd=1-odd
      elseif(np.eq.11) then
! shift 1 and 4, keep odd
         ib=iord(3)-2*lshift
         iord(3)=iord(1)+2*lshift
         iord(1)=ib
      elseif(np.eq.17) then
! shift 1 and 4, change odd
         ib=iord(4)-3*lshift
         iord(4)=iord(1)+3*lshift
         iord(1)=ib
         odd=1-odd
      elseif(odd.eq.0) then
         odd=1-odd
! shift 3 and 4
         ib=iord(4)-lshift
         iord(4)=iord(3)+lshift
         iord(3)=ib
      else
         odd=1-odd
! shift 2 and 3
         ib=iord(3)-lshift
         iord(3)=iord(2)+lshift
         iord(2)=ib
      endif
   enddo loop24
1000 continue
   return
 end subroutine fccpe1111

!/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\

!\addtotable logical function check_minimal_ford
!\begin{verbatim}
 logical function check_minimal_ford(lokph)
! some tests if the fcc/bcc permutation model can be applied to this phase
! The function returns FALSE if the user may set the FORD or BORD bit of lokph
   implicit none
   integer lokph
!\end{verbatim}
   integer nsl,nc,jl,ll,j2,loksp,lokcs
   logical notallowed
   integer, dimension(:), allocatable :: const
   double precision ss
   notallowed=.true.
   nsl=phlista(lokph)%noofsubl
   if(btest(phlista(lokph)%status1,PHHASP)) then
! The PHASP bit is set if a parameter has been entered (never cleared)
      write(kou,*)'Permutation must be set before parameters are entered'
      goto 1000
   endif
   if(nsl.lt.4) then
      write(kou,*)'Phase with permutation must have 4 or more sublattices'
      goto 1000
   else
! ordering assumed in first 4 sublattices, that is not really necessary
!      ss=phlista(lokph)%sites(1)
      lokcs=phlista(lokph)%linktocs(1)
      ss=firsteq%phase_varres(lokcs)%sites(1)
      nc=phlista(lokph)%nooffr(1)
      allocate(const(nc))
      do jl=1,nc
         loksp=phlista(lokph)%constitlist(jl)
         const(jl)=splista(loksp)%alphaindex
      enddo
      jl=nc
      do ll=2,4
!         if(abs(phlista(lokph)%sites(ll)-ss).gt.1.0D-12) then
         if(abs(firsteq%phase_varres(lokcs)%sites(ll)-ss).gt.1.0D-12) then
            write(kou,12)
12          format(' Permutation requires the same number of',&
                 ' sites in first 4 sublattices')
            goto 1000
         endif
         if(phlista(lokph)%nooffr(ll).ne.nc) then
            write(kou,13)
13          format(' Permutation requires that the number of constituents',&
                 ' are equal'/' in all 4 sublattices for ordering')
            goto 1000
         endif
! one must also check the constituents are identical
         do j2=1,nc
            loksp=phlista(lokph)%constitlist(jl+j2)
            if(splista(loksp)%alphaindex.ne.const(j2)) then
               write(kou,14)
14             format(' Permutation requires that the constituents in the',&
                    ' 4 sublattices for'/' ordering are identical')
               goto 1000
            endif
         enddo
         jl=jl+nc
      enddo
   endif
   notallowed=.false.
1000 continue
   check_minimal_ford=notallowed
   return
 end function check_minimal_ford

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine bccpermuts
!\begin{verbatim}
 subroutine bccpermuts(lokph,nsl,iord,noperm,elinks,nint,jord,intperm,intlinks)
! finds all bcc permutations needed for this parameter
   implicit none
   integer lokph,nsl,noperm,nint
! iord are the endmember constituent indices
! intperm has dimension 24 and contain propagation of interactions ?? 
   integer, dimension(*) :: iord,intperm
! jord(1,int) is the interaction subl. and jord(2,int) the constituent index
   integer, dimension(2,*) :: jord
! these must be allocated here and will be stored in the parameter records
! giving the constituent indices for permutations of endmembers and interactions
   integer, dimension(:,:), allocatable :: elinks
   integer, dimension(:,:), allocatable :: intlinks
!\end{verbatim} %+
   integer ls,l1,l2,l3,loksp,c1,c2,c3,mint,ip,nsame
   integer elal(9),unshift(9),orgem(4),esame(4)
   character pch*64
   logical notdone
! I assume the ordering is in the first 4 sublattices, that could be changed
   if(nsl.lt.4) then
      write(*,*)'3B There must be at least 4 sublattices for bcc option'
      gx%bmperr=4267; goto 1000
   endif
! unifinished
!   write(*,*)'3B implementation of BCC permutations not finished'
!   gx%bmperr=4277
! In BCC the tetrahedron is unsymmetrical, I assume sublattice 1 and 2
! are NEXT-nearest neighbours and also sublattice 3 and 4, i.e.
! G_A:B:C:D = u_AC + u_AD + u_BC + u_BD + v_AB + v_CD where
! u_ij is the nearest neighbour bond (nnb) energy and v_ij the nnnb energy
! NOTE that endmember permutations are different from FCC/HCP
! NOTE that reciprocal parameters have their permutation in its own record
! (not propagated from the first order interaction)
!
! we must rearrange constituents in alphabetcal order in the sublattices
! and change interactions also!  Note we can exchange between sublattice 1&2
! and 3&4 but not between 1&3 for example.
   if(nint.gt.2) then
      write(*,*)'3B Maximum 2nd level interaction with option F'
      gx%bmperr=4268; goto 1000
   endif
! list elal and jord on entering
!   write(*,10)'3B bccperm 1: ',(iord(l2),l2=1,4),(jord(1,l2),jord(2,l2),l2=1,2)
10 format(a,4i4,5x,2i3,3x,2i3)
! rearrange constituents in alphabetical order in the sublattices,
! change interactions also!
! iord is the lowest constituent index in each sublattice (incl interactions)
! rearrange to make have the lowest index in sublattice 1
! NOTE: wildcards have index -99, they should come last!
   c1=10000
   do ls=1,nsl
      if(iord(ls).gt.0) then
         loksp=phlista(lokph)%constitlist(iord(ls))
         elal(ls)=splista(loksp)%alphaindex
         if(elal(ls).lt.c1) then
            c1=elal(ls)
            l1=ls
         endif
      else
! this branch if wildcard, iord(ls)=-99
         elal(ls)=iord(ls)
      endif
   enddo
! save origional sublattice of endmember constituent in orgem
! in order to shift interactions!!
   orgem=0
   unshift=elal
! c1 in sublattice l1 is lowest component index, if l1>1 shift c1 to subl. 1
   if(l1.eq.1) then
! sublattice 1&2 OK but we may have to rearrange sublattice 3&4
      c2=elal(3)
      c3=elal(4)
      if(c3.gt.0) then
! c3 negative means wildcard and do nothing
         if(c2.eq.c1 .and. c3.eq.c1) then
            if(elal(2).ne.c1) then
! elements in subl 1,3 and 4 same, move 2 last
               elal(4)=elal(2)
               elal(2)=c3
               orgem(2)=4
               orgem(4)=2
            endif
         elseif(c2.eq.c1) then
! element in 1 and 3 same, if 4 lower than 2 shift!
            if(c3.lt.elal(2)) then
               elal(4)=elal(2)
               elal(2)=c3
               orgem(4)=2
               orgem(2)=4
            endif
         elseif(c3.lt.c2) then
            elal(4)=c2
            elal(3)=c3
            orgem(3)=4
            orgem(4)=3
         endif
      endif
   elseif(l1.eq.2) then
! if l1=2 then just shift constituents in sublattice 1 and 2
      c2=elal(1)
      elal(1)=c1
      elal(l1)=c2
      orgem(1)=2
      orgem(2)=1
! we may have to rearrange sublattice 3&4
      c2=elal(3)
      c3=elal(4)
      if(c3.gt.0 .and. c3.lt.c2) then
! c3 negative means wildcard
         elal(4)=c2
         elal(3)=c3
         orgem(3)=4
         orgem(4)=3
      endif
   elseif(l1.gt.2) then
! if l1=3 or 4 we must move the constituent in position (7-l1) also
! note if l1=3 then 7-l1=4; l1=4 then 7-l1=3
      c2=elal(1)
      elal(1)=elal(l1)
      c3=elal(2)
      elal(2)=elal(7-l1)
      orgem(1)=l1
      orgem(2)=7-l1
      if(c3.gt.0 .and. c3.lt.c2) then
! c3 negative means wildcard
         elal(3)=c3
         elal(4)=c2
         orgem(3)=2
         orgem(4)=1
      else
         elal(3)=c2
         elal(4)=c3
         orgem(3)=1
         orgem(4)=2
      endif
   endif
!   write(*,9)'3B sorted 1: ',(unshift(ls),ls=1,4),(elal(ls),ls=1,4),l1
! Now the alphabetically first constituent is in sublattice 1
! If 3 elements are equal they should be ordered A:A:A:B or A:B:B:B 
! in all other cases the alphabetical order is OK ??
! ?? if 2 pairs are equal they should be ordered A:A:B:B or A:B:A:B
! ?? if 2 or less equal the alphabetical order is OK
   nsame=0
! problem with NI:FE:NI:FE becomes FE:NI:NI:NI !!
   if(elal(2).eq.elal(1)) then
      if(elal(3).eq.elal(1)) then
! all is OK.  We should have correct alphabetical order in sublattice 3&4
         continue
      endif
   elseif(elal(3).eq.elal(1)) then
! elal(2) =/= elal(1), if elal(3)=elal(4)=elal(1) shift elal(2) to elal(4)
      if(elal(4).eq.elal(1)) then
! change A:B:A:A to A:A:A:B
         c2=elal(2)
         elal(2)=elal(4)
         elal(4)=c2
         orgem(4)=2
         nsame=1
      elseif(elal(4).lt.elal(2)) then
! change A:C:A:B to A:B:A:C
         c2=elal(2)
         elal(2)=elal(4)
         elal(4)=c2
         orgem(4)=2
         nsame=2
      endif
   endif
! shift interactions also!!! orgem(ls) is original sublattice of endmember
! interactions must not be wildcard
!   write(*,9)'3B sorted 2: ',(unshift(ls),ls=1,4),(elal(ls),ls=1,4),nsame
9  format(a,4i4,5x,9i4)
!   write(*,12)'3B orgem: ',orgem,(jord(1,mint),jord(2,mint),mint=1,nint)
12 format(a,4i4,5x,4i4)
   do mint=1,nint
      latloop2: do ls=1,4
         if(jord(1,mint).eq.orgem(ls)) then
! interaction has changed to sublattice ls
!            write(*,13)'3B noshift: ',mint,ls,jord(1,mint),jord(2,mint)
            jord(1,mint)=ls
            loksp=phlista(lokph)%constitlist(jord(2,mint))
            jord(2,mint)=splista(loksp)%alphaindex
!            write(*,13)'3B shifted: ',mint,ls,jord(1,mint),jord(2,mint)
            exit latloop2
         endif
! we come here if interaction in same sublattice but we must change jord(2,mint)
         loksp=phlista(lokph)%constitlist(jord(2,mint))
         jord(2,mint)=splista(loksp)%alphaindex
!         write(*,13)'3B changed: ',mint,ls,jord(1,mint),jord(2,mint)
      enddo latloop2
   enddo
!   write(*,13)'3B interactions: ',(jord(1,mint),jord(2,mint),mint=1,nint)
13 format(a,2(2i5,5x))
! make sure jord are in sublattice order
   if(nint.gt.1) then
      if(jord(1,1).gt.jord(1,2)) then
         l1=jord(1,1)
         jord(1,1)=jord(1,2)
         jord(1,2)=l1
         c1=jord(2,1)
         jord(2,1)=jord(2,2)
         jord(2,2)=c1
      endif
   endif
   if(nint.eq.2) then
! we have two interactions
      if(jord(1,1).ne.jord(1,2) .and. elal(jord(1,1)).eq.elal(jord(1,2))) then
! the interactions are not in the same sublattice but we have the same
! endmember component for the interactions!
         if(jord(2,2).lt.jord(2,1)) then
! The second interacting component is lower alphabetically, in some cases
! we should shift the alphabetical lowest interacting component first
            if(jord(1,1)+jord(1,2).eq.3 .or. jord(1,1)+jord(1,2).eq.7) then
! 1) if both interactions are in sublattice 1&2 or 3&4: A,C:A,B => A,B:A,C
               l1=jord(2,1)
               jord(2,1)=jord(2,2)
               jord(2,2)=l1
!               write(*,*)'3B shifting 1 interaction component to first'
            elseif(elal(3-jord(1,1)).eq.elal(7-jord(1,2))) then
! 2) if the endmember constituents in the other sublattices the same
!                          A,C:D:A,B:D => A,B:D:A,C:D
               l1=jord(2,1)
               jord(2,1)=jord(2,2)
               jord(2,2)=l1
!               write(*,*)'3B shifting 2 interaction component to first'
            endif
         endif
      endif
   endif
!   write(*,10)'3B bccperm 4: ',(elal(l2),l2=1,4),(jord(1,l2),jord(2,l2),l2=1,2)
!-------------------------------------------------------------------------
! now we can start generating permutations <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
! elal(1..4) are now species in alphabetical order (>4 not changed)
! jord(1,int) is sublattice and jord(2,int) is species of interaction int=0,1,2
! wildcards always at the end
! Always generate the endmember permutations
   call bccendmem(lokph,nsl,elal,noperm,elinks)
   if(gx%bmperr.ne.0) goto 1000
   if(nint.ge.1) then
! if first level interaction generate the necessary permutations
      call bccint1(lokph,nsl,elal,noperm,elinks,nint,jord,intperm,intlinks)
      if(gx%bmperr.ne.0) goto 1000
      if(nint.ge.2) then
! if second level interaction generate the necessary permutations
!         write(*,*)'3B calling bccint2',jord(1,2),jord(2,2)
         call bccint2(lokph,nsl,elal,noperm,elinks,nint,jord,intperm,intlinks)
!         write(*,*)'3B back from bccint2',gx%bmperr
         if(gx%bmperr.ne.0) goto 1000
         if(nint.gt.2) then
            write(*,*)'3B Max two level of interactions for BCC permutations'
            gx%bmperr=4275
         endif
      endif
   endif
!   if(gx%bmperr.ne.0) goto 1000
1000 continue
! unifinished
   return
 end subroutine bccpermuts

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine bccendmem
!\begin{verbatim} %-
 subroutine bccendmem(lokph,nsl,elal,noperm,elinks)
! generate an bcc endmember with all permutations
   implicit none
   integer lokph,nsl,noperm
! elal are the endmember species indices
   integer, dimension(*) :: elal
! these must be allocated here and will be stored in the parameter records
! giving the sublattice and constituent indices for each permutation
! of an endmembers
   integer, dimension(:,:), allocatable :: elinks
!   integer, dimension(:,:), allocatable :: intlinks
!\end{verbatim} %+
! endmember perm
! A:A:A:A     1
! A:A:A:B     4 
! A:A:B:B B2  2 A:A:B:B B:B:A:A 
! A:B:A:B B32 4 A:B:A:B A:B:B:A B:A:A:B B:A:B:A
! A:B:B:B     4
! A:A:B:C     4 A:A:B:C A:A:C:B B:C:A:A C:B:A:A
! A:B:A:C     8 A:B:A:C A:B:C:A B:A:A:C B:A:C:A A:C:A:B A:C:B:A C:A:A:B C:A:B:A
! Note the parameter below requires 3 sets of permutations
! A:B:C:D B2  8 A:B:C:D A:B:D:C B:A:C:D B:A:D:C C:D:A:B C:D:B:A D:C:A:B D:C:B:A
! G(BCC,A:B:C:D) = u_AC+u_AD+u_BC+u_BD+v_AB+v_CD, u nn bond, v nnn bond
! A:C:B:D     8
! G(BCC,A:C:B:D) = u_AB+u_AD+u_CB+u_CD+v_AC+v_BD
! A:D:B:C     8
! G(BCC,A:D:B:C) = u_AB+u_AC+u_DB+u_DC+v_AD+v_BC
   integer ls,ip,mperm,cix
   integer, parameter, dimension(16) :: prm4=[1,2,3,4,4,3,1,2,2,1,4,3,3,4,2,1]
   integer, parameter, dimension(32) :: prm8=[1,2,3,4,1,2,4,3,2,1,3,4,2,1,4,3,&
        3,4,1,2,3,4,2,1,4,3,1,2,4,3,2,1]
   character pch*64
!
!   nperm=0
! elal(i) ordered c1<=c2 and c1<=c3 and c3<=c4 and c2<=c4 but maybe c3<=c2
!   if(elal(2).ne.elal(1)) then
! 2 different elements in sublattice 1&2: A:B
!      if(elal(3).ne.elal(4)) then
! 2 different elements in sublattice 3&4: X:Y
!         if(elal(3).ne.elal(1)) then
!            if(elal(3).ne.elal(2)) then
! A:B:C:D = A:B:C:D A:B:D:C B:A:C:D B:A:C:D C:D:A:B C:D:B:A D:C:A:B D:C:B:A
!               nperm=8
!            else
! A:B:B:C = A:B:B:C A:B:C:B B:A:B:C B:A:C:B B:C:A:B B:C:B:A C:B:A:B C:B:B:A
!               nperm=8
!            endif
!         elseif(elal(4).ne.elal(2)) then
! A:B:A:C = A:B:A:C A:B:C:A B:A:A:C B:A:C:A A:C:A:B A:C:B:A C:A:A:B C:A:B:A
!            nperm=8
!         else
! A:B:A:B = A:B:A:B A:B:B:A B:A:A:B B:A:B:A
!            nperm=4
!         endif
!      elseif(elal(3).eq.elal(2)) then
! same constituents in sublattice 2
! A:B:B:B = A:B:B:B B:A:B:B B:B:A:B B:B:B:A
!         nperm=4
!      else
! A:B:C:C = A:B:C:C B:A:C:C C:C:A:B C:C:B:A
!         nperm=4
!      endif
!   elseif(elal(3).eq.elal(4)) then
! same elements in sublattice 1&2: A:A, and in sublattice 3&4: X:Y
!      if(elal(3).eq.elal(1)) then
! A:A:A:A
!         nperm=1
!      else
! A:A:B:B = A:A:B:B, B:B:A:A
!         nperm=2
!      endif
!   else
! A:A:B:C = A:A:B:C A:A:C:B B:C:A:A C:B:A:A
!      nperm=4
!   endif
!------------------------------- same in simpler way
   mperm=0
! find the number of permutations
   if(elal(1).eq.elal(2)) then
      if(elal(3).eq.elal(4)) then
         if(elal(3).eq.elal(1)) then
! A:A:A:A
            mperm=1
         else
! A:A:B:B
            mperm=2
         endif
      else
! A:A:A:B = ...
! A:A:B:C = A:A:B:C A:A:C:B B:C:A:A C:B:A:A
         mperm=4
      endif
   elseif(elal(3).eq.elal(4)) then
!      if(elal(3).eq.elal(2)) then
! A:B:B:B = A:B:B:B B:A:B:B B:B:A:B B:B:B:A
         mperm=4
!      else
! A:B:C:C = A:B:C:C B:A:C:C C:C:A:B C:C:B:A
!         mperm=4
!      endif
   elseif(elal(3).eq.elal(1) .and. elal(4).eq.elal(2)) then
! A:B:A:B =
      mperm=4
   else
! A:B:A:C =
! A:B:B:C =
! A:B:C:D =
      mperm=8
   endif
! Code below is just to check the constituents are correctly sorted
   pch='G(BORD,'
   ip=8
   do ls=1,4
      if(elal(ls).lt.0) then
         pch(ip:)='*:'
      else
! splista is ordered as the species are entered, thus splista(1) is VA
! species(i) is the index in splista of elements in alphabetcal order
         pch(ip:)=trim(splista(species(elal(ls)))%symbol)//':'
      endif
      ip=len_trim(pch)+1
! when we are here there are no interactions
!      if(mint.le.nint .and. jord(1,mint).eq.ls) then
!         pch(ip-1:)=','//trim(splista(species(jord(2,mint)))%symbol)//':'
!         ip=len_trim(pch)+1
!         mint=mint+1
!      endif
   enddo
!
   pch(ip-1:)=';0)'
!   write(*,14)'3B sorted endmember: ',trim(pch),mperm
14 format(a,a,i6)
! now generate values in elinks
   noperm=mperm
   allocate(elinks(nsl,noperm))
! elal is species index, it has to be converted to constituent index
   select case(noperm)
   case default
      write(*,*)'3B unknown permutation for bcc endmember: ',noperm
      gx%bmperr=4269
!------------
   case(1) ! A:A:A:A
      do ls=1,4
! findconst find the constituent index of species elal(ls) in sublattice ls
! for wildcards elal(ls)=-99 that is propagated
         call findconst(lokph,ls,elal(ls),cix)
         if(gx%bmperr.ne.0) goto 1000
         elinks(ls,1)=cix
      enddo
!---------------
   case(2) ! A:A:B:B B:B:A:A
      do ls=1,4
         call findconst(lokph,ls,elal(ls),cix)
         if(gx%bmperr.ne.0) goto 1000
         elinks(ls,1)=cix
      enddo
      do ls=1,2
         call findconst(lokph,ls,elal(ls+2),cix)
         if(gx%bmperr.ne.0) goto 1000
         elinks(ls,2)=cix
      enddo
      do ls=3,4
         call findconst(lokph,ls,elal(ls-2),cix)
         if(gx%bmperr.ne.0) goto 1000
         elinks(ls,2)=cix
      enddo
!--------------
   case(4) ! several different cases but can be treated the same ???
! A:B:A:B B:A:A:B B:A:B:A A:B:B:A  1234 4312 2143 3421
! A:B:C:C C:C:A:B B:A:C:C C:C:B:A  1234 4312 2143 3421 
! A:B:B:B B:B:A:B B:A:B:B B:B:B:A  1234 4312 2143 3421 
!  prm4=[1,2,3,4, 4,3,1,2, 2,1,4,3, 3,4,2,1]
      do mperm=0,noperm-1
         do ls=1,4
            call findconst(lokph,ls,elal(prm4(ls+4*mperm)),cix)
            if(gx%bmperr.ne.0) goto 1000
            elinks(ls,mperm+1)=cix
         enddo
!         write(*,66)mperm,(elinks(ls,mperm+1),ls=1,4)
66       format('3B bccperm: ',i2,5x,4i4)
      enddo
!--------------
   case(8) ! several cases all treated the same
! A:B:C:D A:B:D:C B:A:C:D B:A:C:D, C:D:A:B C:D:B:A D:C:A:B D:C:B:A
! 1234 1243 2134 2143              3412 ...
! A:B:B:C A:B:C:B B:A:B:C B:A:C:B, B:C:A:B B:C:B:A C:B:A:B C:B:B:A
! 1234 1243 2134 2134
! A:B:A:C A:B:C:A B:A:A:C B:A:C:A, A:C:A:B A:C:B:A C:A:A:B C:A:B:A
! 1234 1243 2134
!  prm8=[1,2,3,4, 1,2,4,3, 2,1,3,4, 2,1,4,3,&
!        3,4,1,2, 3,4,2,1, 4,3,1,2, 4,3,2,1]
      do mperm=0,7
         do ls=1,4
            call findconst(lokph,ls,elal(prm8(4*mperm+ls)),cix)
            if(gx%bmperr.ne.0) goto 1000
            elinks(ls,mperm+1)=cix
         enddo
      enddo
   end select
!--------------------
! constiuents in sublattice 5 to nsl are the same in all permutations
!   write(*,77)((elinks(ls,mperm),ls=1,4),mperm=1,noperm)
77 format('3B perm:',4(4i4,2x))
!   write(*,*)'3B adding constituents: ',nsl,noperm
   do mperm=1,noperm
      do ls=5,nsl
! these constituents are the same for all permutations
         call findconst(lokph,ls,elal(ls),cix)
         if(gx%bmperr.ne.0) goto 1000
!         elinks(ls,mperm)=elal(ls)
         elinks(ls,mperm)=cix
!         write(*,*)'3B notperm: ',elal(ls),cix
      enddo
   enddo
!-----------------------
1000 continue
   return
 end subroutine bccendmem

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine bccint1
!\begin{verbatim}
 subroutine bccint1(lokph,nsl,elal,noperm,elinks,nint,jord,intperm,intlinks)
! generate all bcc permutations for a first order interaction
   implicit none
! on entry noperm is the number of permutation of the endmember
! on exit  noperm is the number of permutation of the interaction
   integer lokph,nsl,noperm,nint
! elal are the endmember species indices
   integer, dimension(*) :: elal
! intperm has dimension 24 and contain propagation of interactions ?? 
   integer, dimension(*) :: intperm
! jord(1,int) is the interaction subl. and jord(2,int) the constituent index
   integer, dimension(2,*) :: jord
! these contain the already allocated permutation of the endmember
!   integer, dimension(:,:), allocatable :: elinks
   integer, dimension(nsl,*) :: elinks
! intlinks will be allocated here and will be stored in the parameter records
! giving the constituent indices for permutations of the interactions
! It may be reallocated if the interaction is second level
   integer, dimension(:,:), allocatable :: intlinks
!\end{verbatim} %+
   integer mint,ls,ip,nperm,mperm,cix,incperm,intem,lq,mq,subint(4)
   character pch*64
! this is quite simple, the species jord(1,2) in sublattice jord(1,1) should
! be repeated for all permutations of the endmember in jord(1,1)
!  noperm=1: 1,1,1,1
!  noperm=2: 1,1,2,2, 2,2,1,1
!  nopermg=4: prm4=[1,2,3,4, 4,3,1,2, 2,1,4,3, 3,4,2,1]
!  noperm=8: prm8=[1,2,3,4, 1,2,4,3, 2,1,3,4, 2,1,4,3,&
!                  3,4,1,2, 3,4,2,1, 4,3,1,2, 4,3,2,1]
   integer, parameter :: prm4(16)=[1,2,3,4, 4,3,1,2, 2,1,4,3, 3,4,2,1]
   integer, parameter :: prm8(32)=[1,2,3,4, 1,2,4,3, 2,1,3,4, 2,1,4,3,&
                                   3,4,1,2, 3,4,2,1, 4,3,1,2, 4,3,2,1]
! This is related to the order in prm4
! WOW, comment 2023: I have completely forgotten how shape/reshape works ....
   integer, parameter :: &
        prmint4(4,4)=reshape([1,3,2,4,2,4,1,3,3,2,4,1,4,1,3,2],shape(prmint4))
!
!   integer, parameter :: prmint4(4,4)=[[1,3,2,4],[2,4,1,3],[3,2,4,1],[4,1,3,2]]
  integer, parameter, dimension(8,4) :: &
       prmint8=reshape([1,1,2,2,3,4,3,4, 2,2,1,1,4,3,4,3,&
                        3,4,3,4,1,1,2,2, 4,3,4,3,2,2,1,1], shape(prmint8))
! intperm(1)=number of interaction permutations on level 1 for each endmember
!   on level 1 each endmember permutation has the same
! intperm(2)=total number of permutation links for level 1
! intperm(3..) used for 2nd level
! intlinks(1,iperm) is sublattice with interaction for permutation iperm
! intlinks(2,iperm) is constituent index for permutation iperm
!
! noperm will be updated!!
   nperm=noperm
!   write(*,*)'3B in bccint1: ',jord(1,1),jord(2,1)
! allocate sufficient number of sublattice/constituent pairs for permutations
   allocate(intlinks(2,100))
! incperm is incremented for each permutation stored in  intlinks
   incperm=0
!
   select case(nperm)
   case default
      write(*,*)'illegal endmember permutation in bccint1',nperm
      gx%bmperr=4269
!-------------------------
   case(1) ! same component and interaction in all 4 sublattices
! this is the number of interaction permutation for each endmember
      intperm(1)=4
! intperm(2) is intperm(1) multiplied with number of endmember permutation, 1
      intperm(2)=4
      do ls=1,4
         call findconst(lokph,ls,jord(2,1),cix)
         if(gx%bmperr.ne.0) goto 1000
         incperm=incperm+1
         intlinks(1,incperm)=ls
         intlinks(2,incperm)=cix
      enddo
      if(incperm.ne.intperm(2)) stop 'internal error 3B:17'
!-------------------------
   case(2) ! A:A:B:B and B:B:A:A, two endmembers
! intperm(1) is the number of permutations for each endmember
      intperm(1)=2
! intperm(2) depends on the number of endmember permutations, here 2, thus 4 ??
      intperm(2)=4
      if(jord(1,1).eq.1) then
! for first endmember 2 permutations of interaction with A
         do ls=1,2
            call findconst(lokph,ls,jord(2,1),cix)
            if(gx%bmperr.ne.0) goto 1000
            incperm=incperm+1
            intlinks(1,incperm)=ls
            intlinks(2,incperm)=cix
         enddo
! for second endmember 2 permutations of interaction with A
         do ls=3,4
            call findconst(lokph,ls,jord(2,1),cix)
            if(gx%bmperr.ne.0) goto 1000
            incperm=incperm+1
            intlinks(1,incperm)=ls
            intlinks(2,incperm)=cix
         enddo
      elseif(jord(1,1).eq.3) then
! for first endmember 2 permutations of interaction with B
         do ls=3,4
            call findconst(lokph,ls,jord(2,1),cix)
            if(gx%bmperr.ne.0) goto 1000
            incperm=incperm+1
            intlinks(1,incperm)=ls
            intlinks(2,incperm)=cix
         enddo
! for second endmember 2 permutations of interaction with B
         do ls=1,2
            call findconst(lokph,ls,jord(2,1),cix)
            if(gx%bmperr.ne.0) goto 1000
            incperm=incperm+1
            intlinks(1,incperm)=ls
            intlinks(2,incperm)=cix
         enddo
      else
         write(*,*)'3B interaction on wrong sublattice in BCC',jord(1,1)
         gx%bmperr=4399; goto 1000
      endif
      if(incperm.ne.intperm(2)) stop 'internal error 3B:18'
!-------------------------
   case(4) ! many different permutations,
! there are at least 2 identical species
! A:B:A:B B:A:A:B B:A:B:A A:B:B:A  1234 4312 2143 3421
! A:B:C:C C:C:A:B B:A:C:C C:C:B:A  1234 4312 2143 3421 
! A:B:B:B B:B:A:B B:A:B:B B:B:B:A  1234 4312 2143 3421 
! A:A:B:C C:B:A:A A:A:C:B B:C:A:A  
! set intem to the endmember species index of the sublattice with interaction
      intem=elal(jord(1,1))
      subint=0
      ip=0
      do ls=1,4
         if(elal(ls).eq.intem) then
            subint(ls)=1; ip=ip+1
         endif
      enddo
! ip can be 1, 2 or 3
      select case(ip)
      case default
         write(*,*)'3B illegal case for interaction',ip
         gx%bmperr=4269; goto 1000
!..................
      case(1) ! interaction with a component that appears only once: AX:B:B:B
! intperm(1) is the number of permutations for each endmember
         intperm(1)=1
! intperm(2) depends on the number of endmember permutations, here 4, thus 4 ??
         intperm(2)=4
         incperm=0
! find the sublattice with the endmember
         do ip=1,4
            if(subint(ip).eq.1) lq=ip
         enddo
! if ls=1 the endmember varies 1, 3, 2, 4
!       2                      2, 4, 1, 3
!       3                      3, 2, 4, 1
!       4                      4, 1, 3, 2
! probably one can permute the endmembers in a smarter way ....
!  noperm=4: prm4=[1,2,3,4, 4,3,1,2, 2,1,4,3, 3,4,2,1]
!                  A:B:C:D  D:C:A:B  B:A:D:C  C:D:B:A
! prmint4(1..4,1) =  1, 3, 2, 4 etc.
         do ls=1,4
            call findconst(lokph,prmint4(ls,lq),jord(2,1),cix)
            if(gx%bmperr.ne.0) goto 1000
            incperm=incperm+1
            intlinks(1,incperm)=prmint4(ls,lq)
            intlinks(2,incperm)=cix
         enddo
!..................
      case(2) ! interaction with a component that appears twice: AX:B:A:B
! intperm(1) is the number of permutations for each endmember
         intperm(1)=2
! intperm(2) depends on the number of endmember permutations, here 4, thus 8 ??
         intperm(2)=8
!  noperm=4: prm4=[1,2,3,4, 4,3,1,2, 2,1,4,3, 3,4,2,1]
!                  A:B:A:B  B:A:A:B  B:A:B;A  A;B;B;A
! find the sublattice with the endmember
         lq=0; mq=0
         do ip=1,4
            if(subint(ip).eq.1) then
               if(lq.eq.0) then
                  lq=ip
               else
                  mq=ip
               endif
            endif
         enddo
! create 2 links for each endmember permutation
         do ls=1,4
            call findconst(lokph,prmint4(ls,lq),jord(2,1),cix)
            if(gx%bmperr.ne.0) goto 1000
            incperm=incperm+1
            intlinks(1,incperm)=prmint4(ls,lq)
            intlinks(2,incperm)=cix
            call findconst(lokph,prmint4(ls,mq),jord(2,1),cix)
            if(gx%bmperr.ne.0) goto 1000
            incperm=incperm+1
            intlinks(1,incperm)=prmint4(ls,mq)
            intlinks(2,incperm)=cix
         enddo
!..................
      case(3) ! interaction with a component that appears 3 times: A:BX:B:B
! intperm(1) is the number of permutations for each endmember
         intperm(1)=3
! intperm(2) depends on the number of endmember permutations, here 4, thus 12??
         intperm(2)=12
! create 3 links for each endmember permutation
         do ls=1,4
            do lq=1,4
! subint(lq) is zero for the sublattice with endmember without interaction
               if(subint(lq).ne.0) then
                  call findconst(lokph,prmint4(ls,lq),jord(2,1),cix)
                  if(gx%bmperr.ne.0) goto 1000
                  incperm=incperm+1
                  intlinks(1,incperm)=prmint4(ls,lq)
                  intlinks(2,incperm)=cix
               endif
            enddo
         enddo
      end select
      if(incperm.ne.intperm(2)) stop 'internal error 3B:20'
!----------------------------------------
   case(8) ! many different permutations
! A:B:C:D A:B:D:C B:A:C:D B:A:C:D, C:D:A:B C:D:B:A D:C:A:B D:C:B:A
! A:B:B:C A:B:C:B B:A:B:C B:A:C:B, B:C:A:B B:C:B:A C:B:A:B C:B:B:A
! A:B:A:C A:B:C:A B:A:A:C B:A:C:A, A:C:A:B A:C:B:A C:A:A:B C:A:B:A
!  noperm=8: prm8=[1,2,3,4, 1,2,4,3, 2,1,3,4, 2,1,4,3,&
!                  3,4,1,2, 3,4,2,1, 4,3,1,2, 4,3,2,1]
!  integer, parameter, dimension(4,8) :: prmint8=[1,1,2,2,3,4,3,4,&
!                                                 2,2,1,1,4,3,4,3,&
!                                                 3,4,3,4,1,1,2,2,&
!                                                 4,3,4,3,2,2,1,1]
      intem=elal(jord(1,1))
      subint=0
      ip=0
      do ls=1,4
         if(elal(ls).eq.intem) then
            subint(ls)=1; ip=ip+1
         endif
      enddo
! ip can be 1 or 2
      select case(ip)
      case default
         write(*,*)'3B illegal case for interaction',ip
         gx%bmperr=4269; goto 1000
!..................
      case(1)
! intperm(1) is the number of permutations for each endmember
         intperm(1)=1
! intperm(2) depends on the number of endmember permutations, here 8, thus 4 ??
         intperm(2)=8
         incperm=0
! find the sublattice with the odd endmember (other 3 same)
         do ip=1,4
            if(subint(ip).eq.0) lq=ip
         enddo
! create 1 link for each endmember permutation
         do ls=1,8
            call findconst(lokph,prmint8(ls,lq),jord(2,1),cix)
            if(gx%bmperr.ne.0) goto 1000
            incperm=incperm+1
            intlinks(1,incperm)=prmint4(ls,lq)
            intlinks(2,incperm)=cix
         enddo
!..................
      case(2)
! intperm(1) is the number of permutations for each endmember
         intperm(1)=2
! intperm(2) depends on the number of endmember permutations, here 8, thus 16??
         intperm(2)=16
         incperm=0
! create 1 link for each endmember permutation
         do ls=1,8
            do lq=1,4
               if(subint(lq).ne.0) then
                  call findconst(lokph,prmint4(ls,lq),jord(2,1),cix)
                  if(gx%bmperr.ne.0) goto 1000
                  incperm=incperm+1
                  intlinks(1,incperm)=prmint4(ls,lq)
                  intlinks(2,incperm)=cix
               endif
            enddo
         enddo
      end select
      if(incperm.ne.intperm(2)) stop 'internal error 3B:21'
   end select
! The interacting sublattice may have changed: correct jord(1,1)
!   write(*,*)'3B correct interacting sublattice: ',jord(1,1),intlinks(1,1)
   if(jord(1,1).ne.intlinks(1,1)) then
! important!! if jord(1,2) same as jord(1,1) that must be changed too!!
      if(jord(1,2).eq.jord(1,1)) then
         jord(1,2)=intlinks(1,1)
      endif
      jord(1,1)=intlinks(1,1)
   endif
!----------------------------------------
! Just a check output
   mperm=1
   mint=1
   pch='G(BORD,'
   ip=8
   do ls=1,4
      if(elal(ls).lt.0) then
         pch(ip:)='*:'
      else
! splista is ordered as the species are entered, thus splista(1) is VA
! species(i) is the index in splista of elements in alphabetcal order
         pch(ip:)=trim(splista(species(elal(ls)))%symbol)//':'
      endif
      ip=len_trim(pch)+1
      if(mint.le.1 .and. jord(1,mint).eq.ls) then
         pch(ip-1:)=','//trim(splista(species(jord(2,mint)))%symbol)//':'
         ip=len_trim(pch)+1
         mint=mint+1
      endif
   enddo
   pch(ip-1:)=';0)'
!   write(*,14)'3B sorted interaction 1: ',trim(pch),&
!        intperm(1),intperm(2),incperm
14 format(a,a,3i5)
1000 continue
   return
 end subroutine bccint1

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine bccint2
!\begin{verbatim}
 subroutine bccint2(lokph,nsl,elal,noperm,elinks,nint,jord,intperm,intlinks)
! generate all bcc permutations needed for a ternary or reciprocal parameter
   implicit none
! on entry noperm is the number of permutations of the first interaction
! on exit  noperm is the number of permutations of the second interaction
   integer lokph,nsl,noperm,nint
! elal are the endmember species indices
   integer, dimension(*) :: elal
! intperm has dimension 24 and contain propagation of interactions ?? 
   integer, dimension(*) :: intperm
! jord(1,int) is the interaction subl. and jord(2,int) the constituent index
   integer, dimension(2,*) :: jord
! elinks are the permutations of the endmember
!   integer, dimension(:,:), allocatable :: elinks
   integer, dimension(nsl,*) :: elinks
! on entry intlinks are the permutations of the first interaction
! on exit  intlinks are the permutations of the second interaction
! it must be deallocated and reallocated using int1links
   integer, dimension(:,:), allocatable :: int1links
   integer, dimension(:,:), allocatable :: intlinks
!\end{verbatim}
   integer mint,ls,ip,nperm,mperm,cix,incperm,intem,lq,mq,subint(4)
   integer loksp,np,nz,isp,sub1,shift
   character pch*64
! when we are here we have already generated endmember permutations
! and permutations for the first interaction.
! elal are the constituent indices for the first (ordered) endmember
! elinks are constituent indices for endmember permutations
! jord(1,*) are sublattices, jord(2,*) are species indices of interactions
! intperm(1) is the number of permutations for first interaction
! intperm(2) is total number of interaction links for first interaction
! intperm(3..) should be set here:
! intperm(3) to number of different sets of permutations of 2nd interaction
!            this can be 1 if all equal, otherwise same as intperm(2) (??)
! intperm(3+i) to number of permutation for set i of second interaction
! intperm(4+intperm(2)) to total number of permutations
! intlinks are pairs of sublattice/constituent for permutations 
! intlinks(1:2,1..intperm(2)) already set
! noperm should be set to the number of permutations of this interaction ??
! 
   write(*,7)'3B entering bccint2',jord(1,1),jord(1,2),jord(2,2),&
        nint,noperm,intperm(1),intperm(2),(elal(ls),ls=1,4)
7  format(a,3i4,2x,4i4,2x,4i4,2x,5i4)
   mperm=0
   notternary: if(jord(1,1).ne.jord(1,2)) then
! reciprocal parameter, suck, complicated, noperm is endmember permuations
! elal(*) are species indices of endmembers
! jord(2,*) are species indices of interactions
      if(elal(jord(1,1)).eq.elal(jord(1,2)) .and. &
           jord(2,1).eq.jord(2,2)) then
! we have interaction between the same two elements in two subl A,B:A,B:C:D
! the endmember permutation determine what is C and D and sublattices
!----------------------
         select case(noperm)
         case default
            write(*,*)'3B illegal value of noperm in bccint2'
            gx%bmperr=4277; goto 1000
!----------------------
! BCC permutations, 
         case(1) ! A:A:A:A interaction AX:AX:A:A or AX:A:AX:A
! Trying to understand this in December 2023/BoS
! this is recipocal parameter for B32, it is binary and should be implemented!!
! There are 4 permutations AX:A:AX:A, A:AX:AX:A, AX:A:A:AX and A:AX:A:AX 
! int1: AX:A:A:A    A:AX:A:A   A:A:AX:A 
! int2: AX:AX:A:A   A:AX:AX:A  A:A:AX:AX
!       AX:A:AX:A   A:AX:A:AX  -
!       AX:A:A:AX   -          -           maybe not important
            write(*,*)'3B BCC reciprocal AX:AX:A:A not implemented case1'
            gx%bmperr=4277; goto 1000
!----------------------
         case(2) ! A:A:B:B interaction AX:AX:B:B or A:A:BX:BX
! This is reciprocal parameter in B2 ordering
! int1: AX:A:B:B  A:AX:B:B B:B:AX:A   B:B:A:AX
! int2: AX:AX:B:B   none   B:B:AX:AX    none
! This can handle A,B:A,B:*:*
            intperm(3)=2
            intperm(4)=1
            intperm(5)=0
            intperm(6)=2
            nz=intperm(2)
            loksp=phlista(lokph)%constitlist(jord(2,2))
            isp=splista(loksp)%alphaindex
            write(*,*)'3B reciprocal AB:AB:C:C',intperm(5),jord(1,2)
            if(jord(1,2).eq.2) then
               intlinks(1,nz+1)=2
               call findconst(lokph,intlinks(1,nz+1),isp,intlinks(2,nz+1))
               if(gx%bmperr.ne.0) goto 1000
               intlinks(1,nz+2)=4
               call findconst(lokph,intlinks(1,nz+2),isp,intlinks(2,nz+2))
               if(gx%bmperr.ne.0) goto 1000
            else
               intlinks(1,nz+1)=4
               call findconst(lokph,intlinks(1,nz+1),isp,intlinks(2,nz+1))
               if(gx%bmperr.ne.0) goto 1000
               intlinks(1,nz+2)=2
               call findconst(lokph,intlinks(1,nz+2),isp,intlinks(2,nz+2))
               if(gx%bmperr.ne.0) goto 1000
            endif
!----------------------
         case(4) ! A:B:A:B and a ternary interaction, B can be wildcard
! this is also the B32 binary reciprocal parameter such as A,B:*:A,B:*
! int1: AB:*:A:*    *:AB:A:*    
! int2: AB:*:AB:*   *:AB:AB:*
!       AB:*:*:AB   *:AB:*:AB
! Trying to understand argument ... 2023/BoS
            write(*,11)'3B reciprocal AB:C:AB:C',noperm,(intperm(nz),nz=1,8)
            write(*,12)nint,(jord(1,nz),nz=1,nint),(jord(2,nz),nz=1,nint)
11          format(a,i7,7i3)
12          format(i3,5x,2i3,5x,2i3)
            write(*,*)'3B BCC B32 reciprocal interaction not implemented case4'
            gx%bmperr=4277
!----------------------
         case(8) ! several other ternary excess parameters ignored
            write(*,*)'3B BCC reciprocal interaction not implemented case8'
            gx%bmperr=4277
         end select
!----------------------
      elseif(elal(jord(1,1)).eq.elal(jord(1,2)) .or. &
           jord(2,1).eq.jord(2,2)) then
! in interacting sublattices the endmembers or interactions are the same
! common case 2: A,B:A,C:D:D (where D can be wildcard, A, B or C)
! common case 3: A,C:B,C:D:D (where D can be wildcard, A, B or C)
! 4 permutations: AB:AC:D:D AC:AB:D:D D:D:AB:AC D:D:AC:AB or
! 8 permutations: AB:D:AC:D D:AB:AC:D AB:D:D:AC D:AB:D:AC 
!                 AC:D:AB:D D:AC:D:AB AC:D:D:AB D:AC:D:AB
         select case(noperm)
         case default
            write(*,*)'3B illegal value of noperm in bccint2'
            gx%bmperr=4277; goto 1000
!----------------------
         case(1) ! A:A:A:A interaction AX:AY:A:A or AX:A:AY:A
            write(*,*)'3B BCC reciprocal AX:AY:A:A not implemented case1B'
            gx%bmperr=4277; goto 1000
!----------------------
         case(2) ! A:A:B:B interaction AX:AY:B:B or A:A:BX:BY
! int1: AX:A:B:B  A:AX:B:B   B:B:AX:A   B:B:A:AX
! int2: AX:AY:B:B AY:AX:B:B  B:B:AX:AY  B:B:AY:AX 
            intperm(3)=1
            intperm(4)=1
            intperm(5)=4
            nz=intperm(2)
            loksp=phlista(lokph)%constitlist(jord(2,2))
            isp=splista(loksp)%alphaindex
            write(*,*)'3B reciprocal AB;AB:C:C',intperm(5),jord(1,2)
            if(jord(1,2).eq.2) then
               intlinks(1,nz+1)=2
               call findconst(lokph,intlinks(1,nz+1),isp,intlinks(2,nz+1))
               if(gx%bmperr.ne.0) goto 1000
               intlinks(1,nz+2)=1
               call findconst(lokph,intlinks(1,nz+2),isp,intlinks(2,nz+2))
               if(gx%bmperr.ne.0) goto 1000
               intlinks(1,nz+3)=4
               call findconst(lokph,intlinks(1,nz+3),isp,intlinks(2,nz+3))
               if(gx%bmperr.ne.0) goto 1000
               intlinks(1,nz+4)=3
               call findconst(lokph,intlinks(1,nz+4),isp,intlinks(2,nz+4))
               if(gx%bmperr.ne.0) goto 1000
            else
               intlinks(1,nz+1)=4
               call findconst(lokph,intlinks(1,nz+1),isp,intlinks(2,nz+1))
               if(gx%bmperr.ne.0) goto 1000
               intlinks(1,nz+2)=3
               call findconst(lokph,intlinks(1,nz+2),isp,intlinks(2,nz+2))
               intlinks(1,nz+3)=2
               if(gx%bmperr.ne.0) goto 1000
               call findconst(lokph,intlinks(1,nz+3),isp,intlinks(2,nz+3))
               if(gx%bmperr.ne.0) goto 1000
               intlinks(1,nz+4)=1
               call findconst(lokph,intlinks(1,nz+4),isp,intlinks(2,nz+4))
               if(gx%bmperr.ne.0) goto 1000
            endif
!----------------------
         case(4) ! A:B:A:B not much used ??
! This is the B32 reciprocal AB:*:AB:*
            write(*,*)'3B BCC interaction not implemented case 4B'
            gx%bmperr=4277
!----------------------
         case(8) ! several
            write(*,*)'3B BCC interaction not implemented case 8B'
            gx%bmperr=4277
         end select
!----------------------
      else
! in subl with interactions neither interaction elements nor endmember sames
! like A,B:B,C:D:E
         write(*,*)'3B BCC reciprocal interaction not implemented 20'
         gx%bmperr=4277
      endif
!-------------------------------------------------------------
   else ! this is the ternary permutation
! if second interaction in same sublattice as first it is simple!!
! A,B,C:X:Y:Z has exactly the same permutations as A,B:X:Y:Z      
! NOT STORED CORRECTLY, bug when listing, also for option F!!! (never tested)
      intperm(3)=1
      intperm(4)=1
! intperm(4+intperm(3)) should be total number of permutations!!
! intperm(2) is number of endmeber+first interaction permutations
      intperm(5)=2*intperm(2)
      nz=intperm(2)
      loksp=phlista(lokph)%constitlist(jord(2,2))
      isp=splista(loksp)%alphaindex
      write(*,*)'3B ternary: ',trim(splista(species(jord(2,2)))%symbol),&
           nz,intlinks(1,1),isp
      do np=1,intperm(2)
         intlinks(1,nz+np)=intlinks(1,np)
         call findconst(lokph,intlinks(1,np),isp,intlinks(2,nz+np))
         if(gx%bmperr.ne.0) goto 1000
      enddo
   endif notternary
! Code below is just to check the constituents are correctly sorted
900 continue
   mint=1
   pch='G(BORD,'
   ip=8
   do ls=1,4
      if(elal(ls).lt.0) then
         pch(ip:)='*:'
      else
! splista is ordered as the species are entered, thus splista(1) is VA
! species(i) is the index in splista of elements in alphabetcal order
         pch(ip:)=trim(splista(species(elal(ls)))%symbol)//':'
      endif
      ip=len_trim(pch)+1
910   continue
      if(mint.le.nint .and. jord(1,mint).eq.ls) then
         pch(ip-1:)=','//trim(splista(species(jord(2,mint)))%symbol)//':'
         ip=len_trim(pch)+1
         mint=mint+1
         goto 910
      endif
   enddo
   pch(ip-1:)=';0)'
   write(*,14)'3B sorted interaction 2: ',trim(pch),intperm(4+intperm(3))
14 format(a,a,4i5)
1000 continue
   return
 end subroutine bccint2

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine tdbrefs
!\begin{verbatim}
 subroutine tdbrefs(refid,line,mode,iref)
! store a reference from a TDB file or given interactivly
! If refid already exist and mode=1 then amend the reference text
   implicit none
   character*(*) refid,line
   integer mode,iref
!\end{verbatim}
   integer ip,ml,nr,mc,nc,jl
! make sure refid is left adjusted
   ip=0
10 ip=ip+1
   if(ip.gt.len(refid)) then
      gx%bmperr=4154; goto 1000
   endif
   if(refid(ip:ip).eq.' ') goto 10
   if(ip.gt.1) refid=refid(ip:)
! make it upper case
   call capson(refid)
! look if refid already exist
   do iref=1,reffree-1
      if(refid.eq.bibrefs(iref)%reference) then
         if(mode.eq.1) then
!            write(*,70)i,refid,bibrefs(i)%refspec
!70          format('3B tdbrefs: ',i4,a,a)
!            deallocate(bibrefs(iref)%refspec)
!            deallocate(bibrefs(iref)%nyrefspec)
            deallocate(bibrefs(iref)%wprefspec)
            goto 200
         else
! reference already exist and no changes needed
            goto 1000
         endif
      endif
   enddo
! if bibliographic reference does not exist do not create
   if(mode.eq.1) goto 1000
   iref=reffree
   reffree=reffree+1
   bibrefs(iref)%reference=refid
200 continue
   ml=len_trim(line)
!   nr=(ml+63)/64
!   allocate(bibrefs(iref)%refspec(nr))
   if(ml.gt.1024) then
      write(*,*)'Bibliographic references longer than 1024 will be truncated'
      mc=nwch(1024)+1
   else
      mc=nwch(ml)+1
   endif
   allocate(bibrefs(iref)%wprefspec(mc))
! This requires Fortran 2003/2008 standard
!   allocate(character(len=mc) :: bibrefs(iref)%nyrefspec)
!   mc=1
!   nc=0
!   bibrefs(iref)%nyrefspec=line(1:mc)
   bibrefs(iref)%wprefspec(1)=ml
   call storc(2,bibrefs(iref)%wprefspec,line(1:ml))
!   write(*,202)'3B newref: ',iref,refid,nr,line(1:min(32,len_trim(line)))
!202 format(a,i4,1x,a,i3,1x,a)
!   do jl=1,nr
! 1-64       mc=1, nc=64
! 65-122
!      bibrefs(iref)%refspec(jl)=' '
!      nc=nc+min(ml,64)
!      bibrefs(iref)%refspec(jl)=line(mc:nc)
!      mc=nc+1
!      ml=ml-64
!   enddo
1000 continue
   return
 end subroutine tdbrefs

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine enter_equilibrium
!\begin{verbatim}
 subroutine enter_equilibrium(name,number)
! creates a new equilibrium.  Allocates arrayes for conditions
! components, phase data and results etc.
! returns index to new equilibrium record
! THIS CAN PROBABLY BE SIMPLIFIED, especially phase_varres array can be
! copied as a whole, not each record structure separately ... ???
   implicit none
   character name*(*)
   integer number
!\end{verbatim} %+
! allocate
   TYPE(gtp_phase_varres), pointer :: cpv,cp1
   character name2*64
   integer ieq,ipv,nc,jz,iz,jl,jk,novarres,lokdis,needcs,lokph
   if(.not.allowenter(3)) then
      write(*,*)'3B: not allowed enter equilibrium: ',name
      gx%bmperr=4153; goto 1000
   endif
! if name is empty or has a non-alphabetical letter first generate a name ??
   name2=name
   call capson(name2)
!   write(*,3)'3B In enter equilibria: ',name,noofph,eqfree,csfree,highcs
3  format(a,1x,a,6i5)
   if(.not.proper_symbol_name(name2,0)) then
! the name must start with a letter A-Z and contain letters, numbers and _
      gx%bmperr=4122
      goto 1000
   endif
   call findeq(name2,ieq)
   if(gx%bmperr.eq.0) then
! error as equilibrium with this name already exists
      gx%bmperr=4123
      goto 1000
   else
! Error code 4124 means no such equilibrium, OK as we are creating it!
! Any other error code will cause error return
      if(gx%bmperr.ne.4124) goto 1000
      gx%bmperr=0
   endif
   if(eqfree.le.maxeq) then
      ieq=eqfree
      eqfree=eqfree+1
   endif
   number=ieq
   if(ocv()) write(*,*)'3B create eq',eqfree,maxeq,ieq
! allocate data arrayes in equilibrium record
   eqlista(ieq)%nexteq=0
   eqlista(ieq)%eqname=name2
   eqlista(ieq)%eqno=ieq
   eqlista(ieq)%weight=-one
   eqlista(ieq)%comment=' '
! component list and matrix, if second or higher equilibrium copy content
   if(ocv()) write(*,*)'3B: entereq 1: ',maxel,ieq,noofel
   if(ieq.eq.1) then
! allocate large arrays as we do not know what system will be calculated
      allocate(eqlista(ieq)%complist(maxel))
      allocate(eqlista(ieq)%compstoi(maxel,maxel))
      allocate(eqlista(ieq)%invcompstoi(maxel,maxel))
      allocate(eqlista(ieq)%cmuval(maxel))
      eqlista(ieq)%cmuval=zero
! this is a bit meaningless but skipping it has given raise to strange errors
      eqlista(ieq)%compstoi=zero
      eqlista(ieq)%invcompstoi=zero
      do jl=1,maxel
         eqlista(ieq)%compstoi(jl,jl)=one
         eqlista(ieq)%invcompstoi(jl,jl)=one
! valgrind complained this was not set !!
         eqlista(ieq)%complist(jl)%chempot=zero
      enddo
! Maybe valgrind complained of this ... it can have to do with -finit-local-zero
      eqlista(ieq)%status=0
      eqlista(ieq)%status=ibset(eqlista(ieq)%status,EQNOEQCAL)
   else
      eqlista(ieq)%status=0
! we should set some status bits ...
      eqlista(ieq)%status=ibset(eqlista(ieq)%status,EQNOEQCAL)
      allocate(eqlista(ieq)%complist(noofel))
! copy mass of components, maybe other components?
      do jl=1,noofel
         eqlista(ieq)%complist(jl)%mass=firsteq%complist(jl)%mass
      enddo
      allocate(eqlista(ieq)%compstoi(noofel,noofel))
      allocate(eqlista(ieq)%invcompstoi(noofel,noofel))
      allocate(eqlista(ieq)%cmuval(noofel))
! this is a bit meaningless but skipping it has given raise to strange errors
      eqlista(ieq)%compstoi=zero
      eqlista(ieq)%invcompstoi=zero
      do jl=1,noofel
         eqlista(ieq)%compstoi(jl,jl)=one
         eqlista(ieq)%invcompstoi(jl,jl)=one
      enddo
      eqlista(ieq)%cmuval=zero
      if(ocv()) write(*,*)'3B: entereq 1B: '
      do jl=1,noofel
         eqlista(ieq)%complist(jl)%splink=firsteq%complist(jl)%splink
         eqlista(ieq)%complist(jl)%phlink=firsteq%complist(jl)%phlink
         eqlista(ieq)%complist(jl)%status=firsteq%complist(jl)%status
!         if(firsteq%complist(jl)%phlink.gt.0) then
! only if there is a defined reference state
         eqlista(ieq)%complist(jl)%refstate=firsteq%complist(jl)%refstate
         eqlista(ieq)%complist(jl)%tpref=firsteq%complist(jl)%tpref
         eqlista(ieq)%complist(jl)%chempot=zero
         do jk=1,noofel
            eqlista(ieq)%compstoi(jl,jk)=firsteq%compstoi(jl,jk)
            eqlista(ieq)%invcompstoi(jl,jk)=firsteq%invcompstoi(jl,jk)
         enddo
         if(allocated(firsteq%complist(jl)%endmember)) then
            iz=size(firsteq%complist(jl)%endmember)
            if(ocv()) write(*,*)'3B: entereq 1E: ',iz
            allocate(eqlista(ieq)%complist(jl)%endmember(iz))
            eqlista(ieq)%complist(jl)%endmember=&
                 firsteq%complist(jl)%endmember
         endif
!         endif
      enddo
   endif
!   write(*,*)'3B enter_eq 2, after this segmentation fault'
! these records keep calculated values of G and derivatives for each phase
! For phase lokph the index to phase_varres is in phlista(lokph)%cslink
! For phase lokph the index to phase_varres is in phlista(lokph)%linktocs(ics)
   if(ocv()) write(*,*)'3B: entereq 2: ',maxph
   alleq: if(ieq.eq.1) then
      needcs=2*maxph
      allocate(eqlista(ieq)%phase_varres(needcs))
      firsteq=>eqlista(ieq)
! %multiuse is used for axis and direction of a start equilibrium
      firsteq%multiuse=0
! we should also set phstate in all phase_varres to 0 to avoid uninitiated
! test of phase status in test_phase_status!!
      do ipv=1,needcs
         firsteq%phase_varres(ipv)%phstate=0
      enddo
! endif is at label 900, no need for goto
!      goto 900
   else
      eqlista(ieq)%multiuse=0
! UNFINISHED vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv
! this is not good, csfree is not the last used phase_varres
! there may be allocated records after and unallocated before !!
!      if(highcs.ne.csfree-1) then
!         write(*,*)'3B Beware, problems with varres records!',csfree,highcs
!      endif
      novarres=highcs
! the next line should be removed when highcs correctly implemented
      novarres=csfree-1
      iz=noofph
!^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
! for ieq>1 allocate an estimated number of phase_varres records
! for extra composition sets added later
!      allocate(eqlista(ieq)%phase_varres(iz+10))
! I had a case with 4 components, 1 phase+disordered fraction set
! and with 4 compositon sets!!
      needcs=2*noofph+2*noofel+10
      if(csfree.gt.needcs .or. highcs.gt.needcs) then
         write(*,*)'3B Error allocating phase_varres: ',needcs,csfree,highcs
         needcs=max(csfree,highcs)+10
      endif
! the +10 should cater for compostion sets created due to miscibility gaps
! and also disordered fractions sets
      allocate(eqlista(ieq)%phase_varres(needcs))
!      write(*,*)'3B enter_eq 2B, after this segmentation fault'
!      write(*,*)'3B varres: ',ieq,size(eqlista(ieq)%phase_varres),iz
      if(ocv()) write(*,*)'3B varres: ',ieq,size(eqlista(ieq)%phase_varres)
! now copy the current content of firsteq%phase_varres to this equilibrium
! note, the SELECT_ELEMENT_REFERENCE phase has phase number 0
! and phase_varres index 1, the number of phase_varres records is not the
! same as number of phases ....
      novarres=needcs
! copy also unused varres records, we do not really how many is used ...
      copypv: do ipv=1,novarres
! note eqlista(1) is identical to firsteq
         if(.not.allocated(firsteq%phase_varres(ipv)%yfr)) then
! UNFINISHED this handels unallocated records below novarres
!            write(*,*)'3B problem creating varres record',ipv
! BUT what about allocated after !!! no problem so far but .............
            cycle copypv
         endif
         cp1=>eqlista(1)%phase_varres(ipv)
         cpv=>eqlista(ieq)%phase_varres(ipv)
         cpv%nextfree=cp1%nextfree
         cpv%phlink=cp1%phlink
         cpv%phstate=cp1%phstate
         cpv%status2=cp1%status2
         cpv%abnorm=cp1%abnorm
         cpv%prefix=cp1%prefix
         cpv%suffix=cp1%suffix
         cpv%phtupx=cp1%phtupx
! Be careful, in first equilibrium these arrays are dimentioned very large
! allocate and copy arrays
         lokph=cp1%phlink
         if(lokph.le.0) then
! maybe problem here for SELECT_ELEMENT_REFERENCE ??
!            write(*,*)'No phase? ',ipv
            nc=noofel
         else
            nc=phlista(lokph)%tnooffr
         endif
! note SIZE gives rubbish unless array is allocated
         if(ocv()) write(*,*)'3B copy yfr 1: ',nc
! yfr may be allocated if this composition set is a disordered fraction set
         if(allocated(cpv%yfr)) then
            write(*,*)'3B fractions already allocated: ',ieq,ipv
            cycle copypv
         endif
         allocate(cpv%yfr(nc))
         cpv%yfr=cp1%yfr
! problems with phase_varres in equilibrium 2 ...
!         write(*,46)'3B 1: ',cp1%yfr
!         write(*,46)'3B v: ',cpv%yfr
46       format('yfr ',a,10(F7.3))
         allocate(cpv%constat(nc))
         cpv%constat=cp1%constat
!         write(*,*)'3B enter_eq 2C, after this segmentation fault'
         if(allocated(cp1%mmyfr)) then
! problem with mmyfr???  .... no
!            if(ocv()) write(*,*)'3B mmyfr 1: ',ipv,cpv%phlink,nc
            allocate(cpv%mmyfr(nc))
            cpv%mmyfr=cp1%mmyfr
!            write(*,34)'3B mmyfr 2: ',(cpv%mmyfr(jz),jz=1,nc)
34          format(1x,a,10(F7.3))
!         else
!            write(*,*)'3B mmyfr not allocated'
         endif
         jz=size(cp1%sites)
         allocate(cpv%sites(jz))
         cpv%sites=cp1%sites
! these are currently not allocated (ionic liquid model) Maybe not needed??
         if(allocated(cp1%dpqdy)) then
            jz=size(cp1%dpqdy)
            allocate(cpv%dpqdy(jz))
            cpv%dpqdy=cp1%dpqdy
            jz=size(cp1%d2pqdvay)
            allocate(cpv%d2pqdvay(jz))
            cpv%d2pqdvay=cp1%d2pqdvay
         endif
! the values in the following arrays are irrelevant, just allocate and zero
!         write(*,*)'3B enter_eq 2D, after this segmentation fault',ipv,novarres
         cpv%nprop=cp1%nprop
         allocate(cpv%listprop(cp1%nprop))
         allocate(cpv%gval(6,cp1%nprop))
         allocate(cpv%dgval(3,nc,cp1%nprop))
         allocate(cpv%d2gval(nc*(nc+1)/2,cp1%nprop))
         cpv%listprop=0
         cpv%amfu=zero
         cpv%dgm=zero
         cpv%phstate=PHENTERED
         cpv%netcharge=zero
         cpv%gval=zero
         cpv%dgval=zero
         cpv%d2gval=zero
! copy the disordered fraction record, that should take care of all
! array allocations inside the disfra record ???
         cpv%disfra=cp1%disfra
! Claude 2026.10.16: the MQMQA variables of each composition set must be
! copied, the assignment allocates and copies all arrays in mqmqaf
         if(lokph.gt.0) then
            if(btest(phlista(lokph)%status1,PHMQMQX)) cpv%mqmqaf=cp1%mqmqaf
         endif
!-------------------------------------------------------------------
! attempt to correct segmentation fault 2017.12.09/BoS
! This is correct but the varres records for the disordered fraction sets
! will be copied in this loop anyway
!         disordered: if(cpv%disfra%varreslink.gt.0) then
! if there is a disordered phase_varres record that must be taken care of
!            lokdis=cpv%disfra%varreslink
!            eqlista(ieq)%phase_varres(lokdis)%abnorm=&
!                 eqlista(1)%phase_varres(lokdis)%abnorm
! !!!! WOW it really seems to copy a whole phase_varres record just by = !!!
!            eqlista(ieq)%phase_varres(lokdis)=eqlista(1)%phase_varres(lokdis)
! !!! NO!!! an assignment = will only copy local data in the record
!           records accessed by pointers (such as conditions !!!)
!           are not copied and point at at the same records as
!           in the old phase_varres record
!         endif disordered
!-------------------------------------------------------------------
      enddo copypv
!      write(*,*)'3B enter_eq 2E, after this segmentation fault'
   endif alleq
! From here also for first equilibria
900 continue
!   write(*,*)'3B enter_eq 3'
   if(ocv()) write(*,*)'3B: entereq 3: '
! nullify condition links, otherwise "if(associated(..)" does not work
   nullify(eqlista(ieq)%lastcondition)
   nullify(eqlista(ieq)%lastexperiment)
   if(ocv()) write(*,*)'3B set T and P',ieq
! also set default local values of T and P (not conditions)
   eqlista(ieq)%tpval(1)=1.0D3; eqlista(ieq)%tpval(2)=1.0D5
! allocate and copy tpfun result array also for first equilibria
!   jz=size(firsteq%eq_tpres)
   jz=maxtpf
!   write(*,*)'3B enter_eq 4',jz,maxsvfun
   if(ocv()) write(*,*)'3B: entereq 4: ',jz,maxsvfun
!    write(*,*)'3B create equil tpres size ',jz,notpf()
! Valgrind wants us to initiate eq_tpres%forcenewcalc !!!
! This is probably quite messy as eq_pres are pointers???
!! eq_tpres already allocated in gtp_init???
!   allocate(eqlista(ieq)%eq_tpres(jz))
   if(.not.allocated(eqlista(ieq)%eq_tpres)) then
!      if(ieq.ne.1) then
!         write(*,*)'3B Allocating eq_tpres for equil: ',ieq,jz,freetpfun
         allocate(eqlista(ieq)%eq_tpres(jz))
!      endif
   endif
! this should be done in init_tpfun (gtp3Z.F90) ??
   do iz=1,jz
      eqlista(ieq)%eq_tpres(iz)%forcenewcalc=0
   enddo
! allocate result array for state variable functions (svfunres)
   if(ocv()) write(*,*)'3B maxsvfun: ',ieq,maxsvfun,jz
!   write(*,*)'3B Allocating svfunres for equilibrium: ',name(1:len_trim(name))
   allocate(eqlista(ieq)%svfunres(maxsvfun))
! convergence criteria PHTUPX
   eqlista(ieq)%xconv=firsteq%xconv
   eqlista(ieq)%gdconv(1)=firsteq%gdconv(1)
   eqlista(ieq)%gdconv(2)=firsteq%gdconv(2)
   eqlista(ieq)%maxiter=firsteq%maxiter
1000 continue
   if(ocv()) write(*,*)'3B finished enter equilibrium',ieq
   return
 end subroutine enter_equilibrium !allocate

!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\!/!\

!\addtotable subroutine geneqname
!\begin{verbatim}
 subroutine geneqname(text)
! creates a equilibrium name like EQ_x where x is the freeq in text
   implicit none
   character text*(*)
!\end{verbatim}
   integer ip
   text='EQ_'
   ip=4
   call wriint(text,ip,eqfree)
!   write(*,*)'3B eqname: ',trim(text),len_trim(text),eqfree
1000 continue
 end subroutine geneqname

!/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\

!\addtotable subroutine enter_many_equil
!\begin{verbatim}
 subroutine enter_many_equil(cline,last,pun)
! executes an enter many_equilibria command
! and creates many similar equilibria from a table
! pun is file units for storing experimental dataset, pun(i)>0 if i is open
   implicit none
   character*(*) cline
   integer last,pun(9)
!\end{verbatim}
! enter many_equilibria
! by default all phases suspended
! 1 entered phases <list>
! 2 fixed phases <list>
! 3 dormant phases <list>
! 4 conditions ....
! 5 experiments ....
! 6 calculate symbols <list>
! 7 list state_variables <list> 
! 8 table_start
! <equil name> values in columns ...
! 9 table_end
!10 referece state
!11 plot_data
!12 not used
!
! values required by @<column> will appear in table in column order
! EXAMPLE:
! enter many_equilibria
! fixed 1 liquid @1
! condition T=1000 p=1e5
! experiment x(liq,cr)=@2:@3 x(@1,cr)=@4:10%
! table_start
! <equil name> bcc 0.15 0.02 0.20
! ...
! table_end
! expanded experiment line:
! experiment x(liq,cr)=0.15:0.02 x(bcc,cr)=0.20:10%
!
! ncom is numbor of command, ncol is max number of columns in tables
   integer, parameter :: ncom=12,ncol=9
   character (len=12), dimension(ncom), parameter :: commands=&
!        123456789.12...123456789.12...123456789.12...123456789.12
       ['FIXED       ','ENTERED     ','DORMANT     ','CONDITIONS  ',&
        'EXPERIMENTS ','CALCULATE   ','LIST        ','TABLE_START ',&
        'COMMENT     ','REFERENCE_S ','PLOT_DATA   ','            ']
   character*128 rowtext(ncom),text*128,dummy*128,tval*24,savetitle*24
   character*128 eqlin(ncom),eqname*24,plotdatafile*8,encoded*24
   character*512 curdir
   integer dcom,kom,done(ncom),ip,jp,kp,ival,jval,neq,slen,shift,ieq,nystat
   integer iel,iph,ics,maxcol,jj
   type(gtp_equilibrium_data), pointer ::ceq
   double precision xxx,xxy,pxx,pyy,tpa(2),xarr(6)
! This is to know where to store column values from a row
   TYPE gtp_row
      integer column,position
   end type gtp_row
   type(gtp_row), dimension(ncom,ncol) :: colvar,coleq 
   logical plotfile
!
   done=0
   plotfile=.FALSE.
   do ip=1,ncom-1
      colvar(ip,1)%column=0
      rowtext(ip)=' '
   enddo
   maxcol=0
   dcom=0
100 continue
   call gparcdx('Table head line: ',cline,last,5,text,' ','?Enter many equil')
   kom=ncomp(text,commands,ncom,last)
   if(kom.le.0) then
      write(kou,110)text(1:len_trim(text))
110   format('Error in subcommand to enter many: ',a)
      gx%bmperr=4278; goto 1000
   endif
! the table_start command means end of head, generate one equilibria per row
   if(kom.eq.8) goto 299
! =================================================================
! the heading is stored in character array rowtext(1..12)
! Keep the whole line, the only thing we handle now are column references
   dcom=dcom+1
   rowtext(dcom)=cline
!=====================================================================
! seach for column indicators @digit (0< digit <=9)
   ip=1
200 continue
!  write(*,*)'3B at 200: ',rowtext(kom)(ip:len_trim(rowtext(kom))),ip
   jp=index(rowtext(dcom)(ip:),'@')
   if(jp.gt.0) then
! only a single digit allowed!!
      ival=ichar(rowtext(dcom)(ip+jp:ip+jp))-ichar('0')
      if(ival.le.0 .or. ival.gt.9) then
         write(*,*)'3B Error in line: "',trim(rowtext(dcom)),'"'
         gx%bmperr=4399; goto 1000
      endif
! maxcol is the maximal column referred to in the head
      if(ival.gt.maxcol) maxcol=ival
      if(ival.le.0 .or. ival.gt.9) then
! column 0 is name of equilibrium, not a value
         write(kou,*)ival,rowtext(dcom)(1:jp+1)
210      format('Illegal column for variable: ',i3,': ',a)
         gx%bmperr=4399; goto 1000
      else
         do kp=1,ncol
            if(colvar(dcom,kp)%column.eq.0) then
               if(kp.lt.ncol) colvar(dcom,kp+1)%column=0
               colvar(dcom,kp)%column=ival
               colvar(dcom,kp)%position=ip+jp-1
               goto 250
            endif
         enddo
!         write(kou,240)ncol,dcom,rowtext(dcom)(1:len_trim(rowtext(dcom)))
240      format('More than ',i2,' column variables used in row ',i3/a)
         gx%bmperr=4279; goto 1000
! no problem, continue
250      continue
      endif
      ip=ip+jp
      if(ip.lt.len_trim(rowtext(dcom))) then
         goto 200
      endif
   endif
! force reading next command line from file or keyboard
   last=len(cline)
   goto 100
!
!------------------------------------------------------------
! Now start generating one equilibrium per line in table
299 continue
   neq=0
300 continue
! we must not destroy the values in colvar and rowtext!!
   coleq=colvar
   eqlin=rowtext
! This is input of lines of the many-equilibria
   call gparcx('Table row: ',cline,last,5,text,' ','?Enter table row')
! allow empty lines
   if(len_trim(text).le.1) goto 300
! remove TAB characters
   call untab(text)
! make all upper case
   call capson(text)
!   write(*,*)'3B 300: ',cline(1:len_trim(cline))
   if(text(1:5).eq.'TABLE') then
! finish if first word on line is "TABLE" meaning TABLE_END
! the beginning has already passed
      write(kou,310)neq
310   format('Created ',i5,' equilibria')
      goto 1000
   endif
! values are in column order,the digit after @
   ip=0
   values: do ival=0,maxcol
! value in column ival should replace all @digit in all lines, allow "," in tval
      call getext(text,ip,2,tval,' ',slen)
!      write(*,*)'3B tval: ',tval,slen,ival
      if(slen.le.0) then
         write(kou,*)'Table row missing value in column: ',ival
         gx%bmperr=4280; goto 1000
      endif
! first value, in column 0, is equilibrium name
      if(ival.eq.0) then
         eqname=tval; cycle values
      endif
! the column value can be used in several places, also in the same row
      com2: do jp=1,ncom-1
         shift=0
         com3: do kp=1,ncol
            if(coleq(jp,kp)%column.gt.0) then
!               write(*,330)'3B replace: ',jp,kp,coleq(jp,kp)%column,ival,&
!                    shift,tval
330            format(a,2i3,i14,2i4,': ',a)
               if(coleq(jp,kp)%column.eq.ival) then
! insert column value at coleq(jp,kp)%position
                  dummy=eqlin(jp)(coleq(jp,kp)%position+2:)
                  eqlin(jp)(coleq(jp,kp)%position:)=tval
                  eqlin(jp)(coleq(jp,kp)%position+slen:)=dummy
!                  write(*,*)'3B eqlin: ',eqlin(jp)(1:len_trim(eqlin(jp)))
                  shift=shift+slen-2
               else
! we must update all following positions in coleq(jp,...)
!                  write(*,332)'3B shifting: ',jp,kp,coleq(jp,kp)%position,shift
332               format(a,2i3,2x,2i4)
               coleq(jp,kp)%position=coleq(jp,kp)%position+shift
               endif
            else
               cycle com2
            endif
         enddo com3
      enddo com2
   enddo values
! check the final equilibrium description
   neq=neq+1
!   write(*,*)'3B New equilibrium: ',eqname,dcom
!   do kom=1,dcom
!      write(kou,340)neq,kom,eqlin(kom)(1:len_trim(eqlin(kom)))
!340   format('3B cc',2i3,' :',a)
!   enddo
!========================================================================
! create the equilibrium using the row values
!   write(*,*)'3B enter equilibrium: ',eqname,ieq
   call enter_equilibrium(eqname,ieq)
   if(gx%bmperr.ne.0) goto 1000
!   write(*,*)'3B entered equilibrium: ',eqname
   call selecteq(ieq,ceq)
!   write(kou,515)eqname,ieq
!515 format('3B Entered equilibrium: ',a,' with number ',i4)
! by default set all phases suspended
   ip=-1; jp=1; nystat=PHSUS; xxx=zero
!   write(*,*)'3B suspending all phases'
   call change_phase_status(ip,jp,nystat,xxx,ceq)
!   call change_many_phase_status(tval,nystat,xxx,ceq)
   if(gx%bmperr.ne.0) goto 1000
!========================================================================
! now set values for the equilibrium description with dcom lines
! THESE COMMANDS IS NOT INTERACTIVE, they should be read from a file
   do jval=1,dcom
      kom=ncomp(eqlin(jval),commands,ncom,last)
!      write(*,12)'3B eqlin: ',jval,trim(eqlin(jval)),last,kom
12    format(a,i3,' "',a,'" ',2i3)
      SELECT CASE(kom)
!---------------------------
      CASE DEFAULT
         write(*,*)'Error generating equilibrium: ',trim(eqlin(jval))
!---------------------------
      CASE(1,2)! fixed and entered phases
! pick up the number of moles of the phases as first argument after command
         call getext(eqlin(jval),last,1,tval,'1.0',slen)
         ip=1
         call getrel(tval,ip,xxx)
         if(buperr.ne.0) then
            write(*,11)'3B Line causing error: ',trim(eqlin(jval))
11          format(/a,' "',a,'"'/)
            gx%bmperr=4281; goto 1000
         endif
         nystat=PHFIXED
         if(kom.eq.2) nystat=PHENTERED
         if(eolch(eqlin(jval),last)) then
            write(*,*)'3B no phase name after status command'
            gx%bmperr=4282; goto 1000
         endif
         call change_many_phase_status(eqlin(jval)(last:),nystat,xxx,ceq)
         if(gx%bmperr.ne.0) goto 1000
!---------------------------
      CASE(3)! domant phases
         nystat=PHSUS
         xxx=zero
         call change_many_phase_status(eqlin(jval)(last:),nystat,xxx,ceq)
         if(gx%bmperr.ne.0) goto 1000
!---------------------------
      CASE(4)! conditions
         ip=0
         call set_condition(eqlin(jval)(last:),ip,ceq)
         if(gx%bmperr.ne.0) goto 1000
!---------------------------
      CASE(5)! experiments
         ip=0
!         write(*,*)'3B exp: "',trim(eqlin(jval)(last:)),'"',jp
         call enter_experiment(eqlin(jval)(last:),ip,ceq)
         if(gx%bmperr.ne.0) goto 1000
!---------------------------
      CASE(6)! calculate symbol
         if(.not.allocated(ceq%eqextra)) then
            allocate(ceq%eqextra(3))
            ceq%eqextra(2)=' '
            ceq%eqextra(3)=' '
         endif
         ceq%eqextra(1)=eqlin(jval)(last:)
!---------------------------
      CASE(7)! list state variables and modelled properties
         if(.not.allocated(ceq%eqextra)) then
            allocate(ceq%eqextra(3))
            ceq%eqextra(1)=' '
            ceq%eqextra(3)=' '
         endif
         ceq%eqextra(2)=eqlin(jval)(last:)
!---------------------------
!      CASE(8)! table start should never occur
!---------------------------
      CASE(9)! comment
         ceq%comment=eqlin(jval)(last:)
!---------------------------
      CASE(10)! reference state
         call gparcx('Component name: ',eqlin(jval),last,1,tval,' ',&
              '?Enter many equil')
         call find_component_by_name(tval,iel,ceq)
         if(gx%bmperr.ne.0) goto 1000
         call gparcx('Reference phase: ',eqlin(jval),last,1,tval,'SER ',&
              '?Enter many equil')
         if(tval(1:4).eq.'SER ') then
!            write(kou,*)'Reference state is stable phase at 298.15 K and 1 bar'
! this means no reference phase, SER is at 298.15K and 1 bar
            iph=-1
         else
            call find_phase_by_name(tval,iph,ics)
            if(gx%bmperr.ne.0) goto 1000
! temperature * means always to use current temperature
            xxy=-one
            call gparrx('Temperature: /*/: ',eqlin(jval),last,xxx,xxy,&
                 '?Enter many equil')
            if(buperr.ne.0) then
!               write(*,*)'3B buperr: ',buperr
               buperr=0
               tpa(1)=-one
            elseif(xxx.le.zero) then
               tpa(1)=-one
            else
               tpa(1)=xxx
            endif
            xxy=1.0D5
            call gparrdx('Pressure: ',eqlin(jval),last,xxx,xxy,&
                 '?Enter many equil')
            if(xxx.le.zero) then
               tpa(2)=xxy
            else
               tpa(2)=xxx
            endif
         endif
!         write(*,*)'3B Reference T and P: ',tpa
         call set_reference_state(iel,iph,tpa,ceq)
!---------------------------
      CASE(11)! PLOT_DATA
         call getint(eqlin(jval),last,ip)
         if(buperr.ne.0) then
            write(kou,*)'Dataset number must be 1 to 9',buperr
         elseif(ip.eq.0) then
! this is a special plotdata file for calculated values, store in eqextra(3)
            if(.not.allocated(ceq%eqextra)) then
               allocate(ceq%eqextra(3))
               ceq%eqextra(1)=' '
               ceq%eqextra(2)=' '
            endif
            ceq%eqextra(3)=' 0 '//eqlin(jval)(last:)
!            write(*,*)'3B eqextra(3): ',trim(ceq%eqextra(3))
         else
            if(ip.le.0 .or. ip.gt.9) then
               write(*,*)'3B plot_data dataset must be from 1 to 9'
               goto 1000
            endif
! this is for plot datafile 1 to 9
            if(pun(ip).eq.0) then
! open file
               pun(ip)=30+ip
               plotdatafile='oc_many0'
               plotdatafile(8:8)=char(ichar('0')+ip)
!               call getcwd(curdir)               
!               write(*,*)'3B current dir: ',trim(curdir)
!               write(*,*)'3B working dir: ',trim(workingdir)
               write(*,77)plotdatafile//'.plt',trim(workingdir)
77             format('3B Plot data written on ',a/3x,'in directory: ',a)
               open(pun(ip),file=trim(workingdir)//'/'//plotdatafile//'.plt',&
                    access='sequential',status='unknown')
               call getrel(eqlin(jval),last,pxx)
               call getrel(eqlin(jval),last,pyy)
               call getint(eqlin(jval),last,iel)
               if(buperr.ne.0) then
                  write(*,*)'3B Incorrect values in plot_data: ',&
                       trim(eqlin(jval))
                  buperr=0
               endif
               if(eolch(eqlin(jval),last)) then
                  savetitle='Unknown'
               else
                  savetitle=trim(eqlin(jval)(last:))
               endif
!                  write(pun(ip),600)iel,trim(eqlin(jval)(last:))
               write(pun(ip),600)
600            format('# GUNPLOT file generated by enter many_equilibria '/&
     'set title "Open Calphad 5 : with GNUPLOT"'/&
     'set xlabel "whatever"'/&
     'set ylabel "whatever"'/&
     'set key bottom right'/&
     '#'/'# You can use expressions to convert values:'/&
     '# using (1-$3):2 means x-value is "1-value in column 3",',&
     ' y-value is column 2'/'#'/&
     '# pt pointtype 1 +, 2 x, 3 star, 4 square, 5 filled square, 6 circle',/&
     '#',14x,'7 filled circle, 8 triangle up, 9 filled triangle up'/&
     '#',14x,'10 triangle down, 11 filled triangle down, 12 romb'/&
     '#',14x,'13 filled romb, 14 pentad, 15 filled pentad, 16 same as 1 etc'/&
     '# ps pointsize'/'#'/&
     '# To make a nice plot with different symbols for each experimentalist'/&
     '# add a plot command for each pointtype with a separate title like:'/&
     '# plot "-" using 2:3 with points pt 3 ps 1 title "Author A",\ '/&
     '# "" using 2:3 with points pt 4 ps 1 title "Author B",\ '/&
     '# etc  (see GNUPLOT documentation)',/&
     '# and add a single "e" after the last line for each pointtype '/'#'/&
     'plot "-" using 2:3:4 with points pt variable ps 1 title "please add id"')
! finished opening file
            else
! This is for reading plot_data values when the file is open
               call getrel(eqlin(jval),last,pxx)
               call getrel(eqlin(jval),last,pyy)
               call getint(eqlin(jval),last,iel)
               if(buperr.ne.0) then
                  write(*,*)'3B Incorrect values in plot_data',&
                       trim(eqlin(jval))
                  buperr=0
               endif
               if(eolch(eqlin(jval),last)) then
                  savetitle='Unknown'
               endif
            endif
! write the plot_data values on the file
            write(pun(ip),610)' ',ip,pxx,pyy,iel
610         format(a,i2,2x,2(1pe14.6),i3,5x,a)
! endif data_plot type
         endif
! endif buperr
!---------------------------
!      CASE(12)! unused
!         continue
      end SELECT
   enddo
!
! force reading next row with values for another equilibrium
   last=len(cline)
   goto 300
!
1000 continue
   if(gx%bmperr.ne.0) write(*,*)'Error return from enter_many_equil',gx%bmperr
! we can have many enter many with plot data, do not close here!
! The file(s) will be closed when the command  enter range
!   if(plotfile) then
!      write(pun,1010)
!1010  format('e'/'pause mouse'/)
!      close(pun)
!   endif
   return
 end subroutine enter_many_equil

!/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\

!\addtotable subroutine mqmqa_species
!\begin{verbatim}
 subroutine mqmqa_species(name1,inline,nend)
! almost identical to subroutine mqmqa_species(inline,const,nend,...
! called from readtdb in gtp3E.F90.  If nend<0 initiate to 1
! called also from gtp3EY, OCenterspecies
! the species is created at the end if all is OK
! can take input from database file or terminal
! name1 is OC species name. Must contain / followd by letter
! inline is A/B or A,C/B or A/B,D or A,C/B,D with , and /
!         where A, B, C etc must be entered species
!         possible inline: "Fe,Al/Si1/4O,Al2/3O" ???
! it has to decode the list of species A, B, C or D
   implicit none
   integer nend
!  nend inncremented for each endmember constituent, set -1 at first call
! name2 is the stoichiometry,dimension maxconst! check for overflow
   character*(*) name1, inline
!   type(gtp_equilibrium_data), pointer :: ceq
!\end{verbatim}
! Claude 2026.11.06: the max 99 quads (2 digits after -Q) removed, after
! -Q99 the numbers continue -Q100, -Q101 ...  max is maxconst
!   integer, parameter :: f1=maxconst
!   integer, parameter :: f1=200
! const is array of all quadruplet names, 
! mqxquads is maxium number of quads, mqq is max number of species in quads
! Claude 2026.11.06: maxquads was 99, mqq was 30 but qstoi is indexed by
! the element index which can be larger than 30
   integer, parameter :: maxquads=maxconst,mqq=maxel
! it will be all quads
   character const(maxquads)*24
   integer ip,lenc,jp,kp,ncat,ntot,isp(4),loksp,loksparr(4),nspel,thiscon,s1
   integer jelno(9),ielno(9),nextra,ee,nel,order1,order2,lat,nquad,ij,ik
   logical endmember,sametwice1,sametwice2,nomqmqava,partial_quad
   logical already_warned
   character*24 cation1,species(4),quaderr
   character quadname*64,ch1*1,elnames(9)*2
   integer :: nseq=0
   character seqnum*8
! save anion species index
!   integer anionspix
! beginning of text to save in species record
   integer sinsp
   double precision val,qstoi(mqq),smass,qsp,extra(5),stoi(20),double(4)
   double precision vazero,totstoi
! Claude 2026.11.10: 2 optional extra reals for FNN pairs, saved in spextra
   integer nfnnextra
   double precision fnnstoi(2)
! Example of input line with "constituents":
! LI/CL 6 6 2.4 LI/O 6 3 2.4 U/CL 6 2 2.4 U/O 6 3 2.4 LI,U/CL 2 6 6
!  LI,U/O 2 6 3 LI/CL,O 6 6 3 U/CL,O 2 6 3 LI,U/CL,O 6 2 6 2 
! The 2.4 for the pairs is the default FNN/SNN ratio
! Added to have correct reference state for SNN quadruplets when elements with
! multiple valencies are used such as U+3 and U+4
! Species representing different valencies of an element have names as UQ4 
! fnnquads store names of FNN quadruplets
   integer nfnnq,nsnnq,pair,qorder(maxconst),haha,zquad
   integer, parameter :: mfnnq=500
   character (len=24) :: fnnquads(mfnnq),snnrefs(4,maxconst-mfnnq)
! warned-once list for no_multiple_species_of_same_element: one entry per
! non-base cation species symbol that has already triggered a warning
   integer, parameter :: mwarned=40
   integer :: nwarned=0
   character (len=24) :: warned(mwarned)
   logical, save :: multiple_element_warning=.TRUE.
! this save is probably redundant
   save nseq,nfnnq,nsnnq,fnnquads,snnrefs,nwarned,warned
!
   mqmqa_secondanion=.false.
   if(nend.lt.0) then
! nend should be a global variable which can be reinitiated with NEW
      nend=0
! mqmqanend not used before 260428: use it to handle cations with valences
      mqmqanend=0
      nwarned=0
   endif
!   write(*,2)trim(inline),trim(name1),nend
2  format('3B in mqmqa_species: "',a,'" "',a,'" ',i3)
! This routine will be called for each mqmqa species entered
! increased %contyp with 4 integers to indices of sublattice species
   if(.not.allocated(mqmqa_data%contyp)) then
! these should not be already allocated but ... who knows 
! sometimes there can be two liquids in the TDB file ....
!      write(*,*)'3B Allocating mqmqa_data, max constituents: ',maxquads
      allocate(mqmqa_data%contyp(14,maxquads))
      allocate(mqmqa_data%constoi(4,maxquads))
      allocate(mqmqa_data%totstoi(maxquads))
! how much each pair is part of a quadruplet, needed for pair fractions
      if(allocated(mqmqa_data%pp)) deallocate(mqmqa_data%pp)
      allocate(mqmqa_data%pp(4,maxquads))
      allocate(mqmqa_data%pinq(12))
      mqmqa_data%contyp=0
      mqmqa_data%nconst=0
      mqmqa_data%constoi=zero
      mqmqa_data%pp=zero
! these values should maybe be saved between calls ....
      nseq=0
      nfnnq=0
      nsnnq=0
   endif
   ip=0
   call capson(inline)
! number of quads
   nquad=0
   mqmqa_data%totstoi=zero
! this set TRUE means VA not allowed in MQMQA phase
   nomqmqava=.TRUE.
100 continue
   if(eolch(inline,ip)) goto 900
   haha=0
! set TRUE below if two species represent the same element, such as Fe2Q, Fe3Q
   sametwice1=.FALSE.; sametwice2=.FALSE.
! 2026-05-23: tracks whether a quad-row commit is in flight; if an error
! reaches label 1000 with this TRUE, the partial row is rolled back.
   partial_quad=.FALSE.
! here a new quadrupole. Third argumment 2 means terminated by space
! getext increment ip by 1 before extracting so decrement first
   ip=ip-1
   sinsp=ip
! trying to extract quad information
!   write(*,*)'3B inline: "',trim(inline),'"',ip
   call getext(inline,ip,2,quadname,' ',lenc)
   if(buperr.ne.0) then
      write(*,*)'3B error reading name of quadrupole'
      buperr=0; goto 1000
   endif
!   write(*,*)'3B quadname 3: ',trim(quadname),ip
! a ":" terminates list of quadrupoles
   if(quadname(1:1).eq.':') goto 900
! a slash / separate species in different sublattices   
! if a species does not exist skip this quadrupole (not an error)
   jp=index(quadname,'/')
   if(jp.le.0) then
      write(*,55)trim(quadname),trim(inline)
55    format('3B line 7951 missing / in quadrupole "',a,'"'/'inline: ',a)
      gx%bmperr=4399; goto 1000
   endif
   isp=0
   double=one
   kp=index(quadname,',')
!   write(*,*)'3B quadrupole: ',trim(quadname),kp,jp
   order1=0
   if(kp.gt.0 .and. kp.lt.jp) then
! there are two cation species in an SNN
      species(1)=quadname(1:kp-1)
      species(2)=quadname(kp+1:jp-1)
      call find_species_by_name_exact(species(1),isp(1))
      call find_species_by_name_exact(species(2),isp(2))
! debug
      if(allocated(mqmqa_data%cations)) then
! this may be useful if a cation have several valences ...
         mqmqa_data%cations=[mqmqa_data%cations, &
              species(1)(1:4), species(2)(1:4)]
      else
         mqmqa_data%cations=[species(1)(1:4), species(2)(1:4)]
      endif
!      write(*,*)'3B quad: ',trim(species(1)),' and ',trim(species(2))
      if(gx%bmperr.ne.0) then
! This normal if species not selected
!         write(*,*)'3B cannot find cations in: ',trim(quadname(1:jp-1)),&
!              ' maybe not selected'
         goto 810
      endif
      ncat=2
   else
! There is a single cation, maybe FNN or quad with two anions (not implemented)
      species(1)=quadname(1:jp-1)
      call find_species_by_name_exact(species(1),isp(1))
      if(gx%bmperr.ne.0) then
! This normal if species not selected
!         write(*,*)'3B cannot find cation: ',trim(species(1)),&
!              ' maybe not selected'
         goto 810
      endif
      isp(2)=0
      ncat=1
! this is because a single cation should have stoichimetry 2.0/bonds
      double(1)=2.0D0
   endif
!-------------------
! the cation(s) exist, now check anions, jp is position of /
   kp=index(quadname(jp:),',')
   order2=0
   if(kp.gt.0) then
! there are two anions
      ntot=ncat+1
      species(ntot)=quadname(jp+1:jp+kp-2)
!      write(*,*)'3B anion1: ',species(ntot)
      call find_species_by_name_exact(species(ntot),isp(ntot))
!      call find_species_record(species(ntot),isp(ntot))
      if(gx%bmperr.ne.0) then
! This normal if species not selected
!         write(*,*)'3B cannot find anion: ',trim(species(ntot)),&
!              ' maybe not selected'
         goto 810
      endif
      ntot=ntot+1
      species(ntot)=quadname(jp+kp:)
! this is a second anion
! Claude 2026.10.21: no message, the TDB read skips the quad silently
!      write(kou,*)'3B second anion found "',trim(species(ntot)),'" aborting.'
! Claude 2026.11.06: two anions are now accepted (multi-anion MQMQA)
!      mqmqa_secondanion=.true.
!      gx%bmperr=4399; goto 1000
!      write(kou,*)'3B two anions detected, only one normally allowed: ',&
!           trim(species(ntot))
!      write(kou,*)'3B Continue parsing (c) or terminate (default)? '
!      read(*,'(a)')ch1
!      if(ch1.ne.'c' .and. ch1.ne.'C') then
!         gx%bmperr=4399; goto 1000
!      endif
!   write(kou,*)'3B Continuing with two anions; downstream results may be wrong'
!
      call find_species_by_name_exact(species(ntot),isp(ntot))
!      call find_species_record(species(ntot),isp(ntot))
      if(gx%bmperr.ne.0) then
! This normal if species not selected
!         write(*,*)'3B cannot find anion: ',trim(species(ntot)),&
!              ' maybe not selected'
         goto 810
      endif
   else
! a single anion
      ntot=ncat+1
      species(ntot)=quadname(jp+1:)
!      write(*,*)'3B anion: ',species(ntot)
      call find_species_by_name_exact(species(ntot),isp(ntot))
!      call find_species_record(species(ntot),isp(ntot))
      if(gx%bmperr.ne.0) then
! This normal if species not selected
!         write(*,*)'3B cannot find anion: ',trim(species(ntot)),&
!              ' maybe not selected: ',trim(quadname)
         goto 810
      endif
! this is because a single cation should have stoichimetry 2.0/bonds
      mqmqa_data%anionspix=isp(ntot)
!      write(*,*)'3B save anion: ',species(ntot),mqmqa_data%anionspix
      double(ntot)=2.0D0
   endif
! When no_multiple_species_of_same_element=.TRUE., reject a 2-cation quad
! only when the same species name appears before and after the comma in
! the cation pair (e.g. U_A,U_A/CL).  Different species names are always
! allowed even if they share an element (e.g. U_A,U_B/CL).
   if(no_multiple_species_of_same_element .and. ncat.eq.2) then
! This test is temporary, it has to be refined
      if(trim(species(1)).eq.trim(species(2))) then
         write(kou,1147)trim(species(1)),trim(quadname)
1147     format('3B quad rejected: cation "',a, &
              '" appears before and after the comma in: ',a)
         goto 810
      endif
   endif
!-------------------------- added by Claude ....
! New code 22.12.14/BoS to handle element with multiple valences
! Maybe modifying code 26.04.28 to handle element with multiple valences
! we have to save the SNNs reference to its FNN quads 
! FNN are First NearestNeighbours with 2 constituents
! Note the SNN may be entered before the FNN
   if(ntot.eq.2) then
      nfnnq=nfnnq+1
! qorder is used when rearranging the quads in alphabetical order
      qorder(mqmqa_data%nconst+1)=nfnnq
      if(nfnnq.gt.size(fnnquads)) then
         write(*,61)nfnnq,size(fnnquads)
61       format('3B Too many quads in MQMQA liquid ',2i3)
         nfnnq=nfnnq-1
         gx%bmperr=4399
         goto 1000
      endif
      fnnquads(nfnnq)=quadname
   else
      nsnnq=nsnnq+1
      qorder(mqmqa_data%nconst+1)=-nsnnq
      do ij=1,4
         snnrefs(ij,nsnnq)=' '
      enddo
! we have to generate the FNN constituents of this SNN, very clumsy
      ik=0
      do ij=1,ncat
         do kp=ncat+1,ntot
            ik=ik+1
            snnrefs(ik,nsnnq)=trim(species(ij))//'/'//species(kp)
         enddo
      enddo
!      write(*,62)'3B found SNN constituent ',nsnnq,trim(quadname),ntot,&
!           (trim(snnrefs(ij,nsnnq)),ij=1,ik)
62    format(a,i3,1x,a,1x,i3,': ',(a,1x,a,1x,a,1x,a))
   endif
   
! end new code...............
! double(1..4) should be 2.0 for species 1..4 single in the sublattice
! if the species has been rearranged we must rearrange the stoichiometry also   
!   write(*,77)'3B species: ',(trim(species(kp)),isp(kp),kp=1,ntot)
77 format(a,4(a,i5,2x))
!----------------------------------------------------------
! we have found all species, we have a new quadrupol
   mqmqa_data%nconst=mqmqa_data%nconst+1
! 2026-05-23: from here on, an error before contyp(10,thiscon) is set to
! -loksp leaves a row with contyp(10)=0; label 1000 uses partial_quad to
! roll that back.
   partial_quad=.TRUE.
!   write(*,*)'3B mqmqa_data%nconst ',mqmqa_data%nconst
   if(mqmqa_data%nconst.gt.maxquads) then
      write(*,777)maxquads
777   format('3B Too many quadrupoles, max ',i3)
      gx%bmperr=4399; goto 1000
   endif
! 2026-05-10 redesign: cat2species / sp2cat / cat2el are now built in
! correlate_const_and_quads (gtp3XQ.F90) where contyp(11..14) gives the
! settled splista indices.  Calling cationswith_valencies during quad
! parsing gave inconsistent indices because find_species_by_name_exact
! returns different values before vs after Z2/CL is registered.
!   call cationswith_valencies(ncat,isp,trim(species(1)))
!
   thiscon=mqmqa_data%nconst
!   write(*,*)'3B thiscon: ',thiscon
   if(thiscon.ge.maxconst) then
      write(*,*)'3B Too many constituents in MQMQA phase: ',maxconst
      gx%bmperr=4399; goto 1000
   endif
! save sublattice species record for the bonds
!   mqmqa_data%contyp(11,thiscon)=isp(1)
!   mqmqa_data%contyp(12,thiscon)=isp(2)
!   mqmqa_data%contyp(13,thiscon)=isp(3)
!   mqmqa_data%contyp(14,thiscon)=isp(4)
! now read the coordination values, 2, 3 or 4, Z^A_{AB:XY)
   kp=ip
   if(.not.allocated(mqmqa_data%constoi)) then
! I had a segmentation fault here when calling this routine twice
      write(*,*)'3B error mqmqa_data%constoi not allocated'
      gx%bmperr=4399; goto 1000
   endif
! There are always 2 stoichiometries ....
   call getrel(inline,ip,mqmqa_data%constoi(1,thiscon))
   call getrel(inline,ip,mqmqa_data%constoi(2,thiscon))
   if(buperr.ne.0) then
      write(*,*)'3B error reading stoichiometry 2',inline(kp:ip)
      goto 1000
   endif
!
   nfnnextra=0
   if(ntot.eq.2) then
! this is the \zeta value needed to calculate the entropy of pairs
      call getrel(inline,ip,mqmqa_data%constoi(3,thiscon))
! Claude 2026.11.10: TDB files after 2026.11.09 have 2 extra reals for pairs
! SPECIES NA/CL NA/CL 6 6 6 1.00000 1.00000 !
! They must be read here, otherwise "goto 100" below takes 1.00000 as the
! name of a new quad.  In old TDB files the next item is ":" (or the name of
! the next quad when entered interactively), then getrel fails and ip is
! left unchanged.  NOTE getrel does not set buperr=0 when it succeeds.
      if(buperr.eq.0) then
         call getrel(inline,ip,fnnstoi(1))
         if(buperr.ne.0) then
! old format, no extra reals
            buperr=0
         else
! if only one extra real buperr is nonzero and the error is reported below
            call getrel(inline,ip,fnnstoi(2))
            if(buperr.eq.0) nfnnextra=2
         endif
      endif
   elseif(ntot.gt.2) then
      call getrel(inline,ip,mqmqa_data%constoi(3,thiscon))
   endif
   if(ntot.gt.3) call getrel(inline,ip,mqmqa_data%constoi(4,thiscon))
   if(buperr.ne.0) then
      write(*,*)'3B error in stoichiometry: "',inline(kp:ip),'"'
      goto 1000
   endif
! *******************************************************************
! BoS/ 2026.11.06: we may have additional MQMQA species data
! HERE WE MAY HAVE TO EXTRACT DATA FOR THE Z_ij/kl VALUES
!   write(*,444)ip,inline(1:len_trim(inline))
444 format('3B line 8496 additional species data for Z_ij/kl data? ',i3/a)
!********************************************************************
! IF ALL INPUT IS IN ALPHABETICAL ORDER  (incl elements!) IT WORKS
! For non-alphabetical input a very strong link between the
! order of species order and stoichiometry also connected to endmember
! order when species replaced by species .... SUCK   
!********************************************************************
!   if(order2.gt.0) then 
!      val=mqmqa_data%constoi(ntot-1,thiscon)
!      mqmqa_data%constoi(ntot-1,thiscon)=mqmqa_data%constoi(ntot,thiscon)
!      mqmqa_data%constoi(ntot,thiscon)=val
!   endif
!   write(*,33)(mqmqa_data%constoi(jp,thiscon),jp=1,4)
33 format('3B mqmqstoi: ',4F10.4)
! Now we have a quadrupole, create the species and enter contyp and constoi
! sum up the elements in the quadrupole
! VA must have stoichiometry zero otherwise minimizer is confused
   qstoi=zero
   nel=0
   jelno=0
   loksparr=0
   ielno=0
   vazero=zero
   totstoi=zero
! add stoichiometry from all species in the quadrupole
! NOTE multiply stoichiometry with double for either or both sublattices
! NOTE ALSO some elements may appear twice representing different charge!!
   sumstoi: do kp=1,ntot
      call get_species_location(isp(kp),loksp,cation1)
! how is the Va stored in a species?? it has loksp=1
!      write(*,34)trim(cation1),kp,ntot,isp(kp),loksp
34    format('3B stoik: ',a,4i5)
! extract data directly from the local arrays
      nspel=splista(loksp)%noofel
      do ee=1,nspel
         ielno(ee)=splista(loksp)%ellinks(ee)
         if(ielno(ee).eq.0) then
! TEMPORARY SKIP MQMQA species with vacancies
            write(*,*)'3B Warning quad with vacancies ingnored: ',trim(quadname)
            if(ntot.eq.2) then
               if(nfnnq.gt.0) nfnnq=nfnnq-1
            else
               if(nsnnq.gt.0) nsnnq=nsnnq-1
            endif
            mqmqa_data%nconst=mqmqa_data%nconst-1
            partial_quad=.FALSE.
            goto 100
! TEMPORARY TREATMENT OF VA ALONE IN A SUBLATTICE
! ielno(ee)=0 indicate Va, try setting its stoichiometry to zero !!!
!           write(*,'(a,4i3)')'3B Vacancy removed from totstoi:',kp,ee,ielno(ee)
            vazero=vazero-splista(loksp)%stoichiometry(ee)
            stoi(ee)=zero
! must be tested
            write(*,*)'3B Warning quad with vacancies ',&
                 'in a sublattice may not work: ',trim(splista(loksp)%symbol)
! maybe here use mqmqa_data%quadsp to indicate vacancy??
! NOTE species indices changes as we add new species
! This does not work if there are real species on same sublattice as Va
! maybe just ignore Va in sum of stoichiometries?
         else
            stoi(ee)=splista(loksp)%stoichiometry(ee)
         endif
      enddo
!      write(*,*)'3B ielno: ',(ielno(jp),jp=1,nspel)
      if(gx%bmperr.ne.0) goto 1000
      loksparr(kp)=loksp
! loop for all elements in species
      if(nspel.gt.1) then
         write(*,'(a,a,a)')'3B *** Warning, quad species "',&
              trim(cation1),'" has two elements, calculations may fail'
      endif
      elstoi: do jp=1,nspel
         notnew: do ee=1,nel
            if(ielno(jp).eq.jelno(ee)) then
! debug info
! Problems here if species has more than 2 cations ............
! Claude 2026.10.21: multiple valences of an element works, warning removed
!               write(kou,3001)trim(quadname),jp,nspel,ee,nel,thiscon
3001           format('3B Warning: same element twice in: ',&
                    a,2x,2i3,2i3,i3)
!               write(*,3005)thiscon
!               write(kou,3002)(mqmqa_data%constoi(pair,s1),pair=1,4)
! same cation twice in a quad should not be a problem, it will should a 
! different stoichiometry relative to the element by itself and should
! be treated as a quadruplet by itself and form separate mixed quadruplets
! so it must have some kind of unique identifier.
! Example Fe+2 and Fe+3: FeCl2 and FeCl3
!               write(kou,3010)(mqmqa_data%constoi(pair,thiscon),pair=1,4)
3010           format('3B factors: ',4(1pe12.4))
! Or if the same element occur in two anion/cation species, such as Fe+2/Fe+3
! we must treat all elements as new??
!               exit notnew
            endif
         enddo notnew
         if(ee.gt.nel) then
! a new element in this quad
            nel=nel+1
            jelno(nel)=ielno(jp)
            ee=nel
         else
            ee=ielno(jp)
         endif
! ee is element index in species
         elnames(ee)=ellista(ielno(jp))%symbol
! qstoi is the sum of species/element mm in all species of the quadrupole
! element alone in a sublattice should have the stoichiometry doubled
! The stoichiometry should be divided by the coordination number
         qstoi(ee)=qstoi(ee)+&
              double(kp)*stoi(jp)/mqmqa_data%constoi(kp,thiscon)
!         write(*,35)thiscon,kp,ee,nel,jp,&
!              double(kp),qstoi(ee),stoi(jp),mqmqa_data%constoi(kp,thiscon)
35       format('3B qstoi: ',5i5,6F7.4)
         totstoi=totstoi+qstoi(ee)
      enddo elstoi
   enddo sumstoi
   mqmqa_data%totstoi(thiscon)=totstoi
! %totstoi is probably useless, the important part above is removing Va
!   write(*,'(a,i3,F10.4)')'3B totstoi: ',thiscon,mqmqa_data%totstoi(thiscon)
! enter some data in mqmqa_data%contyp; we cannot enter endmember links
! because we need to sort the mqmqa_data%contyp
   endmember=.FALSE.
!   do kp=1,9
   do kp=1,14
      mqmqa_data%contyp(kp,thiscon)=0
   enddo
! DEBUG contyp
!   write(*,3433)8184,' A ',thiscon,trim(quadname),thiscon,&
!        (mqmqa_data%contyp(kp,thiscon),kp=1,14)
3433 format('3B line',i5,' contyp ',a,i3,2x,a/&
          12x,i3,': ',4i3,1x,i4,1x,4i3,1x,i3,1x,4i3)
! I am not sure if %contyp(10,thiscon) is already set to species index?
!   do kp=11,14
!      mqmqa_data%contyp(kp,thiscon)=0
!   enddo
   if(ncat.eq.1) then
      mqmqa_data%contyp(1,thiscon)=2
      if(ntot.eq.ncat+1) then
! this is an endmember
         mqmqa_data%contyp(2,thiscon)=-2
         nend=nend+1
         mqmqa_data%contyp(5,thiscon)=nend
         endmember=.TRUE.
      else
         mqmqa_data%contyp(2,thiscon)=-1
         mqmqa_data%contyp(3,thiscon)=-1
      endif
   else
      mqmqa_data%contyp(1,thiscon)=1
      mqmqa_data%contyp(2,thiscon)=1
      if(ntot.eq.ncat+1) then
         mqmqa_data%contyp(3,thiscon)=-2
      else
         mqmqa_data%contyp(3,thiscon)=-1
         mqmqa_data%contyp(4,thiscon)=-1
      endif
   endif
! temporarily add species location in position  6..9 for all quadrupoles
! For non-endmembers they will be replaced by the endmembers indices
   mqmqa_data%contyp(6,thiscon)=loksparr(1)
   mqmqa_data%contyp(7,thiscon)=loksparr(2)
   mqmqa_data%contyp(8,thiscon)=loksparr(3)
   mqmqa_data%contyp(9,thiscon)=loksparr(4)
! make a copy of this in 11..14
   mqmqa_data%contyp(11,thiscon)=loksparr(1)
   mqmqa_data%contyp(12,thiscon)=loksparr(2)
   mqmqa_data%contyp(13,thiscon)=loksparr(3)
   mqmqa_data%contyp(14,thiscon)=loksparr(4)
   haha=thiscon
   nspel=0
! loop from 0 to include the vacancy, it will be the first element?
! why loop to 20? Well, I assume there is less than 20 different species
   do kp=1,mqq
      if(qstoi(kp).gt.zero) then
         nspel=nspel+1
         ielno(nspel)=kp
! stoichiometry should be divided by coordination number
         stoi(nspel)=qstoi(kp)
      endif
   enddo
! DEBUG contyp
!   write(*,3434)'B',thiscon,(mqmqa_data%contyp(kp,thiscon),kp=1,14)
3434 format('3B contyp',a,': ',i3,': ',4i3,1x,i4,1x,4i3,1x,i3,1x,4i3)
! create the quadname from the species names
   if(mqmqa_data%contyp(1,thiscon).eq.2) then
      quadname=trim(species(1))//'/'
      ntot=2
   else
      quadname=trim(species(1))//trim(species(2))//'/'
      ntot=3
   endif
   kp=len_trim(quadname)
   if(mqmqa_data%contyp(3,thiscon).eq.-1) then
! possibilies:  2 -2 0 0 ; 2 -1 -1 0; 1 1 -2 0; 1 1 -1 -1
      quadname(kp+1:)=trim(species(ntot))//species(ntot+1)
   else
      quadname(kp+1:)=species(ntot)
   endif
   if(sametwice1 .or. sametwice2) then
      write(*,*)'3B same twice: ',sametwice1,sametwice2
      write(*,'(a,a,2i3,5i5)')'3B ielno1: ',trim(quadname),thiscon,nspel,&
           (mqmqa_data%contyp(kp,thiscon),kp=6,9)
      write(*,'(a,i3,10(F10.7))')'3B stoi: ',nspel,(stoi(kp),kp=1,nspel)
   endif
!   write(*,*)'3B quadname 4: ',quadname
! remove , from quadname, keep /
!   kp=index(quadname,',')
!   do while(kp.gt.0)
!      quadname(kp:)=quadname(kp+1:)
!      kp=index(quadname,',')
!   enddo
! the quadname can be ambiguous, for example NASI/FO if there is a NASI/F
   kp=len_trim(quadname)
! check if quad already entered (ignoring the -Qij)
! all constituent names are in const(1..kend)
   do s1=1,thiscon
      if(quadname(1:kp).eq.const(s1)(1:kp)) then
         write(*,567)'3B Same quadruplet twice: "',trim(quadname)//'"',&
              kp,s1,thiscon,'"'//trim(const(s1))//'"'
567      format(a,a,3i3,a)
         write(*,'(a,2i3,a)')'3B ip,inline:',ip,s1,': "'//trim(inline)//'"'
         gx%bmperr=4399; goto 1000
      endif
   enddo
! check we have not too many quads
   nquad=nquad+1
   if(nquad.gt.maxquads) then
      write(*,*)'3B Error, too many quadruplets, max: ',maxquads,nquad
      gx%bmperr=4399
      goto 1000
   endif
! add a suffix _Q !!
!   write(*,*)'3B test seqnum 2: ',seqnum
!   call incnum(seqnum)
! Claude 2026.11.06: Bo decided that no digits are needed after -Q, the
! quad names are unique without them (checked above) and all code finding
! quads compares only up to -Q.  Old names with digits like NA/CL-Q01 in
! macros are still accepted.
!   nseq=nseq+1
!   if(nseq.lt.100) then
!      write(seqnum,'(i2.2)')nseq
!   else
!      write(seqnum,'(i0)')nseq
!   endif
!   quadname(kp+1:)='-Q'//trim(seqnum)
   quadname(kp+1:)='-Q'
! we must return this to enter it also in selsp!!! BUT WITH THE DIGITS!
!   kp=len_trim(quadname)
   name1=quadname(1:kp+2)
!   write(*,600)trim(quadname),nspel,(trim(elnames(kp)),qstoi(kp),kp=1,nspel)
600 format('3B line 8183 enter quad: ',a,i3,4(1x,a,F6.3))
   call enter_species(quadname,nspel,elnames,qstoi)
   if(gx%bmperr.ne.0) then
      write(*,'(a,a,2l2,i5,10i5)')'3B failed to enter quad: ',trim(quadname),&
           sametwice1,sametwice2,&
           gx%bmperr,(mqmqa_data%contyp(kp,thiscon),kp=6,9)
      write(*,'(a,i3,4(F10.6))')trim(quadname),nspel,(qstoi(kp),kp=1,4)
      goto 1000
!   else
!      write(*,*)'3B found MQMQA quad: ',trim(quadname)
   endif
!   write(*,*)'3B returning the quadrupole name'
   const(thiscon)=quadname
! we must use the location of the endmember species?? YES
   call find_species_by_name_exact(quadname,kp)
   if(gx%bmperr.ne.0) then
      write(*,*)'3B quad link from species failed',trim(quadname)
      goto 1000
   endif
! Note cation1 is used to save in quadlist below
   call get_species_location(kp,loksp,cation1)
! save quad index in species record
!   write(*,611)nspel,loksp,kp,thiscon
611 format('3B set link from species to quad',4i5)
!   splista(loksp)%quadindex=thiscon
   splista(loksp)%quadindex=haha
! finally store the input information
   splista(loksp)%mqmqa1=trim(inline)
! Claude 2026.11.10: save the 2 extra reals of an FNN pair (new TDB format)
   if(nfnnextra.eq.2) then
      if(allocated(splista(loksp)%spextra)) deallocate(splista(loksp)%spextra)
      allocate(splista(loksp)%spextra(2))
      splista(loksp)%spextra=fnnstoi
   endif
!   write(*,*)'3B saved quad info: "',splista(loksp)%mqmqa1,'"'
!
!   write(*,612)trim(quadname),kp,loksp,thiscon,haha,splista(loksp)%quadindex
612 format('3B found quad: ',a,6i5)
   if(gx%bmperr.ne.0) goto 1000
!++++++++++++++++++++++++++++++++++++++++++++++++++++++ quads 
! save quadname in quadlist, it is automatically allocated !!!!
   if(haha.eq.1) then
! quadlist is allocatable and can grow by assigning quadnames
! quadlist is defined with 24 characters, each allocated must be same
! quadlist items allocated here, then replaces in alphabetical order in 
      mqmqa_data%quadlist=[cation1]
   else
      mqmqa_data%quadlist=[mqmqa_data%quadlist, cation1]
   endif
!   write(*,*)'3B added to quadlist: ',trim(quadname),haha
! in this place we must store the final constituent index of this species
! the constituents are arranged alphabetical in the call to enter_phase
   mqmqa_data%contyp(10,thiscon)=-loksp
!   write(*,602)thiscon,(mqmqa_data%contyp(kp,thiscon),kp=1,14),&
!        qorder(thiscon),(mqmqa_data%constoi(kp,thiscon),kp=1,4)
!   if(qorder(thiscon).gt.0) then
!      write(*,603)'3B FNN: ',trim(fnnquads(thiscon))
!   else
!      write(*,603)'3B SNN: ',(trim(snnrefs(ij,thiscon)),ij=1,4)
!   endif
!   write(*,3433)8270,'C',thiscon,trim(quadname),thiscon,&
!        (mqmqa_data%contyp(kp,thiscon),kp=1,14)
! loop back to read next quadrupole
!   write(*,*)'-----------------------'
!   do jp=1,thiscon
!      write(*,3434)'X',jp,(mqmqa_data%contyp(kp,jp),kp=1,14)
!   enddo
!   write(*,*)'***********************'
!
   partial_quad=.FALSE.
   goto 100
!-----------------------------------------------------------------------
! illegal quadrupole, skip this quadruple there can be 2-4 reals trailing
800 continue
   write(*,*)'3B quadrupole not selected: ',trim(quadname)
! species not entered, maybe not selected
810 continue
   gx%bmperr=0
   call getrel(inline,ip,val)
   call getrel(inline,ip,val)
   if(buperr.ne.0) goto 1000
! there can be up to 4 reals, this is the third or a new quad or :
   call getrel(inline,ip,val)
   if(buperr.ne.0) then
      ch1=inline(ip:ip)
      call capson(ch1)
      if((ch1.ge.'A' .and. ch1.le.'Z') .or. ch1.eq.':') then
! this is the name of another quadrupole
!         write(*,*)'3B Error reset, continuing'
         buperr=0; goto 100
      endif
   endif
! this is the 4th real or a new quadrupole
   call getrel(inline,ip,val)
   if(buperr.ne.0) then
      if(ip.gt.len(inline)) then
! reading beyond the end of input, maybe acceptable??
         write(*,812)len(inline),inline
812      format('3B line 8192 :',i3,' "',a,'" ?')
         buperr=0; goto 100
      endif
      ch1=inline(ip:ip)
      call capson(ch1)
      if((ch1.ge.'A' .and. ch1.le.'Z') .or. ch1.eq.':') then
! this is the name of another quadrupole
!         write(*,*)'3B Error reset, continuing'
         buperr=0; goto 100
      endif
   endif
! Claude 2026.11.10: an FNN pair in new TDB files has 5 reals, skip the 5th
   call getrel(inline,ip,val)
   if(buperr.ne.0) then
      ch1=inline(ip:ip)
      call capson(ch1)
      if((ch1.ge.'A' .and. ch1.le.'Z') .or. ch1.eq.':') then
! this is the name of another quadrupole
         buperr=0; goto 100
      endif
   endif
!   write(*,*)'3B trying next one'
   goto 100
!------------------------------------------
! jump here when EOL or : detected
! routine may be called again with more quadrupoles if interactive input
! and with loop different from 0
900   continue
! we come here when all constituents read, maybe there are none??
!   if(nend.eq.0) then
!      write(*,*)'3B MQMQA phase has no constituents!'
!      gx%bmperr=4399
!   endif
! With the MQMQA ohase one cannot have composition sets (only one mqmqa_data%)
! indicate that one cannot make gridtests after an equilibrium calculation
!   globaldata%status=ibset(globaldata%status,GSNOAFTEREQ)
   goto 1000
! this is just debug output
   ik=1; ij=1
   do thiscon=1,mqmqa_data%nconst
      if(qorder(thiscon).gt.0) then
         write(*,603)'3B FNN: ',trim(fnnquads(ik))
         ik=ik+1
      else
         write(*,603)'3B SNN: ',(trim(snnrefs(s1,ij)),s1=1,4)
         ij=ij+1
      endif
603   format(a,4(1x,a))
      write(*,602)thiscon,(mqmqa_data%contyp(kp,thiscon),kp=1,14),&
           qorder(thiscon),(mqmqa_data%constoi(kp,thiscon),kp=1,4)
602   format('3B contyp: ',i2,1x,4i3,1x,i3,1x,4i2,1x,i3,1x,4i2,1x,i4/30x,4F10.6)
   enddo
!
1000 continue
! 2026-05-23: roll back a partially-committed quad row so a bad quad
! (e.g. multivalent same-element-twice with mqmqa_multival=.FALSE., a
! second-anion line, or a stoichiometry parse failure) does not leave
! contyp(10)=0 for downstream code to read as a "negative index" error.
   if(partial_quad) then
      if(ntot.eq.2) then
         if(nfnnq.gt.0) nfnnq=nfnnq-1
      else
         if(nsnnq.gt.0) nsnnq=nsnnq-1
      endif
      if(mqmqa_data%nconst.ge.1) then
         mqmqa_data%contyp(:,mqmqa_data%nconst)=0
         mqmqa_data%constoi(:,mqmqa_data%nconst)=zero
         mqmqa_data%totstoi(mqmqa_data%nconst)=zero
         mqmqa_data%nconst=mqmqa_data%nconst-1
      endif
      partial_quad=.FALSE.
   endif
!   write(*,*)'3B leaving mqmqa_species',thiscon
!   write(*,910)nend
910 format('3B found ',i3,' FNN constituents in MQMQA')
   return
 end subroutine mqmqa_species !loop

!/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\

!\addtotable subroutine mqmqa_rearrange
!\begin{verbatim}
 subroutine mqmqa_rearrange(const)
! This routine will scan the mqmqa_data datastructure
! The phase record does not yet exist ...
! and for all non-endmembers replace links to species by links to endmembers
! and calculate and store several useful things
! NOTE the phase is not yet entered!!  we only have arrays with data
   implicit none
! array with names of quadrupole constituents, needed by enter phase!!
   character const(*)*24
!\end{verbatim}
! mqmqa_data contain information needed for the liquid modeled with MQMQA
   integer, parameter :: f1=maxconst
!   integer endmem(2,f1),s1,s2,s3,s4,s5,s6,nend,new(4),need,found,pair
   integer s1,s2,s3,s4,s5,s6,nend,new(4),need,found,pair
   integer subcon1(f1),subcon2(f1),ncon1,ncon2,ix1,ix2,lattice,indx(f1)
   integer top,stack(0:f1),last,mqm1(f1),mqm2(f1),jk,kkk,ll,loksp,nyfas
   integer ee,gg,pix,plink(4),pinq(f1),krux,ccontyp(14,f1)
   character spname1*24,spname2*24
   double precision cconstoi(4,f1),ctotstoi(f1)
!
!   write(*,2)
2  format('3B in mqmqa_rearrange fixing mqmqa_data%contyp and more')
! attempt to fix problem with stoichiometries and order, sort const
   need=mqmqa_data%nconst
! save element index of quad
   if(need.gt.f1) then
      write(*,*)'3B too many constituents, ',need,', max: ',f1
      gx%bmperr=4399; goto 1000
   endif
!   do s1=1,mqmqa_data%nconst
!      write(*,820)'3B Phase constituent: ',s1,trim(const(s1))
!   enddo
!   write(*,8)(trim(const(s1)),s1=1,need)
8  format(/'3B orig: ',20(a,1x))
!   write(*,*)'3B calling MQSORT'
   if(need.gt.1) then
      call mqsort(const,need,indx)
      if(buperr.ne.0) then
         gx%bmperr=4399; goto 1000
      endif
!      write(*,'(a,20i3)')'3B order:  ',(indx(s1),s1=1,need)
   else
      indx(1)=1
   endif
! indx(i) gives the alphabetical order of const(1)
!   write(*,9)(trim(const(indx(s1))),s1=1,need)
!9 format('3B sort: ',20(a,2x))
! set inorder in alphabetical order
!++++++++++++++++++++++++++++++++++++++++++++++ listing of quadlist
!   do s1=1,size(mqmqa_data%quadlist)
!      write(*,9)s1,trim(mqmqa_data%quadlist(s1))
9     format('3B Quadruplet: ',i3,' name: ',a)
!   enddo

!   do s1=1,need
!      inorder(s1)=const(indx(s1))
!   enddo
!   write(*,'(a,10(1x,a))')'3B quads: ',(trim(inorder(s1)),s1=1,need)
!   write(*,*)'3B original order:'
!   do s1=1,need
! NOTE here -%contyp(10,s1) is the order the species were created
!      write(*,7)'3B orig: ',s1,(mqmqa_data%contyp(s2,s1),s2=1,14),&
!           (mqmqa_data%constoi(s2,s1),s2=1,4),&
!           trim(splista(-mqmqa_data%contyp(10,s1))%symbol)
!   enddo
!7  format(a,i2,14i3,i4,4F6.2,1x,a)
! rearrange contyp and constoi according to indx... example:
! original order: 1 2 3 4 5 6 7 8 9
! alphabet order: 7 3 2 5 1 6 8 9 4
! stack: push 1; push 7; push 8; push 9; 9 push 4; push 5: find 5=1
!    stack from top: 5, 4, 9, 8, 7, 1
!    save(5); copy 4 to (5); copy 9 to (4); copy 8 to (9); copy 7 to (8);
! this is the position to store inintial record index
   stack(0)=f1
!   write(*,'(a,20i3)')'3B index: ',(s3,s3=1,need)
!   write(*,'(a,20i3)')'3B sort1: ',(indx(s3),s3=1,need)
!   stop 2
!
! Now the constituents are in alphabetical order, rearrange mqmqa_data%contyp
! %constoi and totat, don't be smart or fast, just copy
   do s1=1,need
      do s2=1,14
         ccontyp(s2,s1)=mqmqa_data%contyp(s2,s1)
      enddo
      do s2=1,4
         cconstoi(s2,s1)=mqmqa_data%constoi(s2,s1)
      enddo
      ctotstoi(s1)=mqmqa_data%totstoi(s1)
   enddo
! now write them back in their correct order
   do s1=1,need
      s3=indx(s1)
      do s2=1,14
         mqmqa_data%contyp(s2,s1)=ccontyp(s2,s3)
      enddo
      do s2=1,4
         mqmqa_data%constoi(s2,s1)=cconstoi(s2,s3)
      enddo
      mqmqa_data%totstoi(s1)=ctotstoi(s3)
! also set correct name in const
      if(-mqmqa_data%contyp(10,s1).le.0) then
         write(*,*)'3B negative index to mqmqa symbol:',s1,&
              -mqmqa_data%contyp(10,s1)
!         const(s1)=splista(-mqmqa_data%contyp(10,s1))%symbol
         stop
      else
         const(s1)=splista(-mqmqa_data%contyp(10,s1))%symbol
      endif
   enddo
! We must correct the order of pairs, they must be from 1 and up !!!
! Later we will change 6..9 in SNN quads to pair indices
   s2=1
   do s1=1,need
      if(mqmqa_data%contyp(5,s1).gt.0) then
         mqmqa_data%contyp(5,s1)=s2
         s2=s2+1
      endif
   enddo
!   write(*,*)'3B in alphabetical order?'
!   do s1=1,need
! NOTE here -%contyp(10,s1) is the order the species were created
!      write(*,7)'3B orig: ',s1,(mqmqa_data%contyp(s2,s1),s2=1,14),&
!           (mqmqa_data%constoi(s2,s1),s2=1,4),trim(const(s1))
!   enddo
!   goto 300
300 continue
   pair=0
! endmem never used !!! skip it
!   endmem=0
!   write(*,*)'3B Loop to set SNN endmembers links to FNN and factor'
   try1: do s1=1,mqmqa_data%nconst
      if(mqmqa_data%contyp(5,s1).gt.0) then
! this is a mixed SNN endmember, only one anion allowed!
         if(mqmqa_data%contyp(8,s1).gt.0) then
            write(*,*)'3B reciprocal quads not implemented'
            gx%bmperr=4399; goto 1000
         endif
         pair=pair+1
         pinq(pair)=s1
!         endmem(1,pair)=mqmqa_data%contyp(6,s1)
!         endmem(2,pair)=mqmqa_data%contyp(7,s1)
! save stoichiometry of each constituent in pp(1..2,s1)
         mqmqa_data%pp(1,s1)=2.0D0/mqmqa_data%constoi(1,s1)
!         mqmqa_data%pp(2,s1)=2.0D0/mqmqa_data%constoi(1,s1)
         mqmqa_data%pp(2,s1)=2.0D0/mqmqa_data%constoi(2,s1)
!        write(*,'(a,2i3,1x,4i3,4(1pe12.4)/27x,4(1pe12.4))')'3B SNN: ',pair,s1,&
!              (mqmqa_data%contyp(s2,s1),s2=6,9),&
!              (mqmqa_data%constoi(s2,s1),s2=1,4),(mqmqa_data%pp(s2,s1),s2=1,4)
!      else
!         write(*,'(a,2i3,1x,4i3,4(1pe12.4))')'3B FNN: ',0,s1,&
!              (mqmqa_data%contyp(s2,s1),s2=6,9),&
!              (mqmqa_data%constoi(s2,s1),s2=1,4)
      endif
! note code above is skipped due to cycle try1
   enddo try1
!
!   write(*,*)'3B allocating pairs: ',pair
   mqmqa_data%npair=pair
!   if(.not.allocated(mqmqa_data%pinq)) then
! the problem with an already allocated mqmqa_data
! was that a TDB file had 2 MQMQA phases .... SUCK
! mqmqa1 data character ... problem reading MQMQA as TDB or XTDB 
! where is pinq set??
!   write(*,*)'3B pinq:',pair,pinq(1),pinq(2),pinq(3)
! Claude 2026.10.16: pinq allocated with 12 in mqmqa_species, pair is the
! number of cations which can be larger when selecting from a big database
   if(size(mqmqa_data%pinq).lt.pair) then
      deallocate(mqmqa_data%pinq)
      allocate(mqmqa_data%pinq(pair))
   endif
   do s1=1,pair
! mqmqa_data%pinq destroyed here, where is it set?
      mqmqa_data%pinq(s1)=pinq(s1)
   enddo
!   write(*,*)'3B pinq1: ',(mqmqa_data%pinq(s2),s2=1,mqmqa_data%npair)
   if(pair.le.0) then
      write(*,*)'3B No pairs among mqmqa constituents!',mqmqa_data%nconst
      gx%bmperr=4399; goto 1000
   endif
! Claude 2026.11.06: check that the reciprocal quads AB/XY are electroneutral
! (swapped Z^A, Z^B in some converted TDB files)
   call mqmqa_check_neutral
   if(gx%bmperr.ne.0) goto 1000
!
!   write(*,*)'3B replace SNN species by pairs: ',mqmqa_data%nconst,pair
!   do s1=1,mqmqa_data%nconst
!      write(*,12)'3B quad1: ',s1,(mqmqa_data%contyp(s2,s1),s2=1,14),&
!           (mqmqa_data%constoi(s2,s1),s2=1,4)
!   enddo
12    format(a,i3,1x,4i2,1x,i3,1x,4i3,1x,i3,1x,4i3,4F5.2,1x,a)
!
   subcon1=0; subcon2=0; ncon1=0; ncon2=0
!   write(*,*)'3B replace species with pairs'
!
   new=0
   loop: do s1=1,mqmqa_data%nconst
      if(mqmqa_data%contyp(5,s1).gt.0) then
! calculate the number of constituents on each sublattice
         lat1: do s2=1,ncon1
            if(mqmqa_data%contyp(6,s1).eq.subcon1(s2)) exit lat1
         enddo lat1
         if(s2.gt.ncon1) then
            ncon1=ncon1+1
            subcon1(ncon1)=mqmqa_data%contyp(6,s1)
         endif
         lat2: do s2=1,ncon2
            if(mqmqa_data%contyp(7,s1).eq.subcon2(s2)) exit lat2
         enddo lat2
         if(s2.gt.ncon2) then
            ncon2=ncon2+1
            subcon2(ncon2)=mqmqa_data%contyp(7,s1)
         endif
!         write(*,'(a,2i3,2x,2i3,2x,a)')'3B FNN: ',ncon1,ncon2,&
!              subcon1(ncon1),subcon2(ncon2),trim(const(s1))
         cycle loop
      endif
!    write(*,'(a,20i3)')'3B pinq2:',(mqmqa_data%pinq(s2),s2=1,mqmqa_data%npair)
!    write(*,'(a,20i3)')'3B pinq3:',(pinq(s2),s2=1,mqmqa_data%npair)
      found=0; need=2
! THIS IS A QUAD WITH 3 OR MORE SPECIES
! Replace CAREFULLY the species with pair pointers
! The order of the pairs MUST reflect the order of %constoi factors
! because when normalizing the pair fractions we need these factors
! AB/XX should have first pair A/X then B/X           b_A b_B b_X
! AA/XY should have first A/X, then A/Y               b_A b_X b_Y
! AB/XY should have pairs in order A/X, A/Y, B/X, BY  b_A b_B b_X b_Y
! BUG: when 2 constituents in 2nd sublattice
      if(mqmqa_data%contyp(9,s1).gt.0) need=4
!      write(*,87)'3B set pair links in quad ',s1,&
!           (mqmqa_data%contyp(s2,s1),s2=6,9)
87    format(a,i3,5x,4i4)
      pix=0
      plink=0
! mqmqa_data%contyp(1,s1) is 1 if two species in first subl., otherwise 2
      krux=3-mqmqa_data%contyp(1,s1)
      do s2=1,krux
         ee=mqmqa_data%contyp(5+s2,s1)
! %contyp(krux+1,s1) indicates (as negative) if one or 2 in second sublattice
         do s3=1,3+mqmqa_data%contyp(krux+1,s1)
! specis is in 5+krux+s3
            gg=mqmqa_data%contyp(5+krux+s3,s1)
!            write(*,'(a,6i3,2x,4i3,2x,2i3)')'3B SNN and pair: ',s1,s2,s3,krux,&
!                 3-mqmqa_data%contyp(krux+1,s1),&
!                 5+krux+s3,(mqmqa_data%contyp(s4,s1),s4=6,9),ee,gg
            fpair: do s4=1,mqmqa_data%npair
               s5=mqmqa_data%pinq(s4)
! s5 is %contyp index of pair s2
!               write(*,*)'3B pair: ',ee,gg,mqmqa_data%contyp(11,s4),&
!                    mqmqa_data%contyp(12,s4)
               if(mqmqa_data%contyp(11,s5).eq.ee .and. &
                    mqmqa_data%contyp(12,s5).eq.gg) then
!                  pix=pix+1; plink(pix)=s5
! not by s5 which is index in %contyp but pair index
                  pix=pix+1; plink(pix)=mqmqa_data%contyp(5,s5)
!                  write(*,*)'3B found pair in %contyp ',s5,pix
                  exit fpair
               endif
            enddo fpair
! if s4 is greater than mqmqa_data%npair we have not found any pair
            if(s4.gt.mqmqa_data%npair) then
               write(*,'(a,2i3,a,i3)')'3B failed search for pair: ',ee,gg,&
                    ' in quadruplet ',s1
! species name should be in splista, or is ee, gg not loksp?
               write(*,838)trim(splista(ee)%symbol),trim(splista(gg)%symbol)
838            format('3B specie in first sublattice "',a,'" or second "',&
                    a,'" not found.')
               write(*,*)'All quad names: '
               do s5=1,mqmqa_data%nconst
                  write(*,839)s5,mqmqa_data%contyp(5,s5),&
                       (mqmqa_data%contyp(s6,s5),s6=10,14)
839               format('3B Quads: ',i3,2x,i3,2x,i3,2x,4i3)
               enddo
               gx%bmperr=4399; goto 1000
            endif
         enddo
      enddo
!----------------------------------------------------
! replace species in 6..9 by plink
!      write(*,887)(mqmqa_data%contyp(s3,s1),s3=6,9),plink
887   format('3B replacing: ',4i4,' by ',4i4)
      do s3=1,4
         mqmqa_data%contyp(5+s3,s1)=plink(s3)
      enddo
   enddo loop
!----------------------
!   write(*,*)'3B replaced all species by pairs'
!   do s1=1,mqmqa_data%nconst
!      write(*,12)'3B quad2: ',s1,(mqmqa_data%contyp(s2,s1),s2=1,14),&
!           (mqmqa_data%constoi(s2,s1),s2=1,4)
!   enddo
! cations and anions
!   write(*,*)'3B Line 8565: number of cations and anions ',ncon1,ncon2
   mqmqa_data%ncon1=ncon1
   mqmqa_data%ncon2=ncon2
! copy the value in constoi(3,s1) for all pairs to qfnnsnn
! Claude 2026.11.06: size was always 50, now at least the number of pairs
   if(allocated(mqmqa_data%qfnnsnn)) then
      if(size(mqmqa_data%qfnnsnn).lt.pair) deallocate(mqmqa_data%qfnnsnn)
   endif
   if(.not.allocated(mqmqa_data%qfnnsnn)) then
      allocate(mqmqa_data%qfnnsnn(max(50,pair)))
   endif
   mqmqa_data%qfnnsnn=zero
   do s1=1,mqmqa_data%nconst
      s2=mqmqa_data%contyp(5,s1)
      if(s2.gt.0) then
         mqmqa_data%qfnnsnn(s2)=mqmqa_data%constoi(3,s1)
         mqmqa_data%constoi(3,s1)=zero
      endif
   enddo
!   do s1=1,mqmqa_data%nconst
!      write(*,34)'3B fixed: ',(mqmqa_data%contyp(s2,s1),s2=1,14)
!   enddo
!-----------------------------------------
! check we have all necessary quadrupoles, the DAT file may not provide all!!
! pairs:
   s1=ncon1*ncon2
!   write(*,*)'3B ncon1,ncon2: ',ncon1,ncon2,s1
   if(s1-pair.ne.0) write(*,*)'3B wrong number of endmembers: ',s1,pair
! binara SNN:  ncon1*(ncon1-1)/2*ncon2 (in both sublattices): 
!              (3)(2) means (3*2/2)*(2) + (3)*(2*1/2) =  6+3 = 9
!              (4)(2) means (4*3/2)*(2) + (4)*(2*1/2) = 12+4 = 16
!              (4)(3) means (4*3/2)*(3) + (4)*(3*2/2) = 18+12 = 30
   s2=ncon1*(ncon1-1)/2*ncon2 + ncon1*ncon2*(ncon2-1)/2
! reciprocal SNN: ncon1*(ncon1-1)/2*ncon2*(ncon2-1)/2
!               (3)(2) means 3*2*1/2 = 3
   s3=ncon1*(ncon1-1)*ncon2*(ncon2-1)/4
!
!  write(*,'(a,5i4)')'3B MQMQA: quads, FNN pairs, binary and reciprocal SNNs:',&
!        mqmqa_data%nconst,s1,s2,s3
   write(*,760)mqmqa_data%nconst,s1,s2,s3
760 format('3B MQMQA quads: ',i3,', with ',i3,' FNN pairs, ',i3,&
         ' binary SNN and ',i3,' reciprocal SNN')
   if(s1+s2+s3-mqmqa_data%nconst.ne.0) then
      write(*,'(a,i5,a,i5)')'3B total number of quadrupoles is wrong, is ',&
           s1+s2+s3,' should be: ',mqmqa_data%nconst
! IN THE FURURE ... we should automatically create the additional quadrupoles
!        call mqmqa_addquads
!        if(gx%bmperr.ne.0) goto 1000
      gx%bmperr=4399; goto 1000
   endif
! They all have zero Gibbs energy of formation.
!   write(*,'(a,i3,2x,2i3,3i5)')'3B some numbers:',mqmqa_data%nconst,&
!        ncon1,ncon2,pair,s1,s2
! according to original MQMQA model we MUST have all quadrupoles
! debug output
!     do s1=1,mqmqa_data%nconst
!        write(*,763)'3B quad3:',s1,(mqmqa_data%contyp(s2,s1),s2=1,14),&
!             (mqmqa_data%constoi(s2,s1),s2=1,4)
!     enddo
763     format(a,i2,i3,3i2,2i4,3i3,2i4,3i3,4F6.2)
! we have to set values in nonpairs for pairpart, pp, it should be stoich of
! the sublattice element 
!   write(*,*)'3B attempt to associate the pair with pairpart'
   pp: do s1=1,mqmqa_data%nconst
      if(mqmqa_data%contyp(5,s1).gt.0) cycle pp
! Claude 2026.11.06: quads with two anions (AA/XY and AB/XY)
      if(mqmqa_data%contyp(2,s1).eq.-1 .or. &
           mqmqa_data%contyp(3,s1).eq.-1) then
         call mqmqa_pp_twoanions(s1)
         if(gx%bmperr.ne.0) goto 1000
         cycle pp
      endif
! an SNN quadruplet
!      write(*,'(a,i3,4i2,i3,1x,4i3,1x,i3,1x,4i3)')'3B %contyp: ',s1,&
!           (mqmqa_data%contyp(s3,s1),s3=1,14)
      do s2=1,4
! s3 is index of a pair in the SNN
         s3=mqmqa_data%contyp(5+s2,s1)
         if(s3.gt.0) then
! if there is a pair link, use s3 to associate %constoi with pair ????
            mqmqa_data%pp(s2,s1)=one/mqmqa_data%constoi(s2,s1)
!            write(*,'(a,3i3,2F12.8,1x,a)')'3B SNN%pp: ',s1,s2,s3,&
!                 mqmqa_data%constoi(s2,s1),mqmqa_data%pp(s2,s1),const(s1)
         endif
      enddo
   enddo pp
!
! DO NOT CHANGE ABOVE, probably necessay for the configurational entropy
! just add what is needed for the asymmetrical excess below
! check what is available in mqmqa_data record
!   write(*,800)mqmqa_data%nconst
!800 format('3B line 8010 we have finished subroutine mqmqa_rearrange: ',i3)
!   do s1=1,mqmqa_data%nconst
! I do not understand many of the indices in this array and I miss some
! for example the element indices of the cations and anions
! I have added 4 arrays: quadel_i, quadel_j, _k _l for element indices in xquad
!      write(*,810)s1,(mqmqa_data%contyp(s2,s1),s2=1,14)
!810   format('3B contyp ',i3,2x,2i3,2x,2i3,i4,2i3,2x,2i3,i5,4i3)
!   enddo
!   do s1=1,mqmqa_data%nconst
!      write(*,820)'Phase constituent: ',s1,trim(const(s1))
!820   format(a,i3,' name: ',a)
!   enddo
!   do s1=1,noofsp
!      write(*,820)'Species: ',s1,trim(splista(species(s1))%symbol)
!   enddo
!
!   write(*,*)'3B We need to add cross references between xquad and fractions'
!
   
!
!   do s1=1,mqmqa_data%nconst
! an AB/XY has 4 FNN paris
!      write(*,'(a,i2,4F10.7,1x,a)')'3B all pairparts: ',s1,&
!           (mqmqa_data%pp(s2,s1),s2=1,4),trim(const(s1))
!   enddo
1000 continue
!   write(*,1010)
1010 format('3B mqmqa_rearrange has verified the data structure')
! maybe also call create_asymmetry in gtp3XQ.F90 ?
   return
 end subroutine mqmqa_rearrange

!/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\

!\addtotable subroutine mqmqa_pp_twoanions
!\begin{verbatim}
 subroutine mqmqa_pp_twoanions(iq)
! Claude 2026.11.06: reference energy factors %pp(1..4,iq) for a quad iq
! with two anions, AA/XY or AB/XY.  Pelton's eq. 17.38 (also used by
! Thermochimica, CompThermoData.f90):
!   g_AB/XY = sum over pairs i/k of w_ik * g'_i/k
!   w_ik = q_k/(2 Z^i Z^k D),  D = q_X/Z^X + q_Y/Z^Y
! where Z^i, Z^k are the coordination numbers of the quad.  In OC the
! reference energy of a quad is sum pp(s,iq)*refg(pair) and the existing
! factors for AB/XX and A/X quads are exactly pp=2*w, so the same is used
! here.  Only the ratio q_X/q_Y is needed, it is taken from the two pairs
! with the first cation: q_X/q_Y = (Z^X/Z^A)_{A/X} / (Z^Y/Z^A)_{A/Y}.
! The pairs in %contyp(6..9,iq) are A/X, A/Y (AA/XY) or A/X, A/Y, B/X, B/Y
! and %constoi(1..4,iq) are Z^A Z^X Z^Y or Z^A Z^B Z^X Z^Y
   implicit none
   integer iq
!\end{verbatim}
   double precision za,zb,zx,zy,qx,qy,dd
   integer p1,p2
!
   p1=mqmqa_data%pinq(mqmqa_data%contyp(6,iq))
   p2=mqmqa_data%pinq(mqmqa_data%contyp(7,iq))
   qx=mqmqa_data%constoi(2,p1)/mqmqa_data%constoi(1,p1)
   qy=mqmqa_data%constoi(2,p2)/mqmqa_data%constoi(1,p2)
   mqmqa_data%pp(:,iq)=zero
   if(mqmqa_data%contyp(1,iq).eq.2) then
! AA/XY, pairs A/X and A/Y
      za=mqmqa_data%constoi(1,iq)
      zx=mqmqa_data%constoi(2,iq)
      zy=mqmqa_data%constoi(3,iq)
      dd=qx/zx+qy/zy
      mqmqa_data%pp(1,iq)=2.0D0*qx/(za*zx*dd)
      mqmqa_data%pp(2,iq)=2.0D0*qy/(za*zy*dd)
   else
! AB/XY, pairs A/X, A/Y, B/X, B/Y
      za=mqmqa_data%constoi(1,iq)
      zb=mqmqa_data%constoi(2,iq)
      zx=mqmqa_data%constoi(3,iq)
      zy=mqmqa_data%constoi(4,iq)
      dd=qx/zx+qy/zy
      mqmqa_data%pp(1,iq)=qx/(za*zx*dd)
      mqmqa_data%pp(2,iq)=qy/(za*zy*dd)
      mqmqa_data%pp(3,iq)=qx/(zb*zx*dd)
      mqmqa_data%pp(4,iq)=qy/(zb*zy*dd)
   endif
   return
 end subroutine mqmqa_pp_twoanions

!/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\

!\addtotable subroutine mqmqa_check_neutral
!\begin{verbatim}
 subroutine mqmqa_check_neutral
! Claude 2026.11.06: check the coordination numbers of the reciprocal quads
! AB/XY.  The default values (Pelton et al. Part IV eqs. 23-24, used by
! Thermochimica when a quad is not listed in the DAT file) are calculated
! from the AB/XX, AB/YY, AA/XY and BB/XY quads.  Some converted TDB files
! (MSTDB-TC_V4.0-261022.TDB) have Z^A and Z^B swapped.  If the TDB values are
! the default values swapped they are swapped back with a warning, also the
! element stoichiometry and mass of the quad species are corrected.  If the
! default values cannot be calculated the quad is tested for electroneutrality
!   q_A/Z^A + q_B/Z^B = q_X/Z^X + q_Y/Z^Y
! with charges from the pairs, q_A/q_X = Z^A/Z^X in the pair A/X etc, and
! swapped if that makes it neutral.
! Called from mqmqa_rearrange when %contyp(11..14) are species locations
! and %pinq is set.
   implicit none
!\end{verbatim}
   integer iq,jj,pax,pay,pbx,sa,sb,sx,sy,lokq,ie,je,iabx,iaby,iaxy,ibxy
   double precision qa,qb,qx,qy,za,zb,zx,zy,dz,err1,err2,dd,df
   double precision da,db,dx,dy,tol
   logical swap
   integer, save :: nwarn=0
   tol=1.0D-5
   do iq=1,mqmqa_data%nconst
! only AB/XY quads, two cations and two anions
      if(mqmqa_data%contyp(5,iq).ne.0) cycle
      if(mqmqa_data%contyp(1,iq).ne.1 .or. mqmqa_data%contyp(3,iq).ne.-1) cycle
      sa=mqmqa_data%contyp(11,iq); sb=mqmqa_data%contyp(12,iq)
      sx=mqmqa_data%contyp(13,iq); sy=mqmqa_data%contyp(14,iq)
      pax=findpair(sa,sx); pay=findpair(sa,sy); pbx=findpair(sb,sx)
      if(pax.eq.0 .or. pay.eq.0 .or. pbx.eq.0) cycle
! charges relative to q_X=1
      qx=one
      qa=mqmqa_data%constoi(1,pax)/mqmqa_data%constoi(2,pax)
      qb=mqmqa_data%constoi(1,pbx)/mqmqa_data%constoi(2,pbx)
      qy=qa*mqmqa_data%constoi(2,pay)/mqmqa_data%constoi(1,pay)
      za=mqmqa_data%constoi(1,iq); zb=mqmqa_data%constoi(2,iq)
      zx=mqmqa_data%constoi(3,iq); zy=mqmqa_data%constoi(4,iq)
      lokq=-mqmqa_data%contyp(10,iq)
      swap=.FALSE.
      iabx=findquad(sa,sb,sx,sx); iaby=findquad(sa,sb,sy,sy)
      iaxy=findquad(sa,sa,sx,sy); ibxy=findquad(sb,sb,sx,sy)
      if(iabx.gt.0 .and. iaby.gt.0 .and. iaxy.gt.0 .and. ibxy.gt.0) then
! default values, zsp(q,s) is Z of species s in quad q
         df=(qa/zsp(iaxy,sa)+qb/zsp(ibxy,sb)+qx/zsp(iabx,sx)+&
              qy/zsp(iaby,sy))/8.0D0
         da=one/((zsp(iabx,sx)/(qx*zsp(iabx,sa))+&
              zsp(iaby,sy)/(qy*zsp(iaby,sa)))*df)
         db=one/((zsp(iabx,sx)/(qx*zsp(iabx,sb))+&
              zsp(iaby,sy)/(qy*zsp(iaby,sb)))*df)
         dx=one/((zsp(iaxy,sa)/(qa*zsp(iaxy,sx))+&
              zsp(ibxy,sb)/(qb*zsp(ibxy,sx)))*df)
         dy=one/((zsp(iaxy,sa)/(qa*zsp(iaxy,sy))+&
              zsp(ibxy,sb)/(qb*zsp(ibxy,sy)))*df)
         if(abs(za-da).le.tol*da .and. abs(zb-db).le.tol*db) cycle
         if(abs(za-db).le.tol*db .and. abs(zb-da).le.tol*da .and. &
              abs(zx-dx).le.tol*dx .and. abs(zy-dy).le.tol*dy) swap=.TRUE.
      endif
      if(.not.swap) then
! test electroneutrality
         dd=qx/zx+qy/zy
         err1=abs(qa/za+qb/zb-dd)
         err2=abs(qa/zb+qb/za-dd)
         if(err1.le.1.0D-6*dd) cycle
         if(err2.le.1.0D-6*dd) then
            swap=.TRUE.
         else
            write(kou,20)trim(splista(lokq)%symbol)
20          format('3B Warning: quad ',a,' is not electroneutral')
            cycle
         endif
      endif
      nwarn=nwarn+1
      if(nwarn.le.10) write(kou,10)trim(splista(lokq)%symbol),za,zb
10    format('3B Warning: quad ',a,' has the cation coordination numbers',&
           ' swapped ',2F10.5,', corrected')
      if(nwarn.eq.10) write(kou,*)'3B ... more corrections not listed'
      mqmqa_data%constoi(1,iq)=zb
      mqmqa_data%constoi(2,iq)=za
! correct the element stoichiometry and mass of the quad species
      do jj=1,2
         if(jj.eq.1) then
            ie=sa; dz=one/zb-one/za
         else
            ie=sb; dz=one/za-one/zb
         endif
         do je=1,size(splista(ie)%ellinks)
            call addstoi(lokq,splista(ie)%ellinks(je),&
                 dz*splista(ie)%stoichiometry(je))
            mqmqa_data%totstoi(iq)=mqmqa_data%totstoi(iq)+&
                 dz*splista(ie)%stoichiometry(je)
         enddo
      enddo
   enddo
   return
 contains
   integer function findpair(sc,san)
! the quad index of the pair sc/san (species locations)
   integer sc,san,kk,qq
   findpair=0
   do kk=1,mqmqa_data%npair
      qq=mqmqa_data%pinq(kk)
      if(mqmqa_data%contyp(11,qq).eq.sc .and. &
           mqmqa_data%contyp(12,qq).eq.san) then
         findpair=qq; return
      endif
   enddo
   end function findpair
   integer function findquad(c1,c2,a1,a2)
! the quad with cations c1,c2 and anions a1,a2 (species locations, c1=c2 or
! a1=a2 for AA/XY and AB/XX), not a pair or reciprocal quad
   integer c1,c2,a1,a2,qq,k1,k2,k3
   findquad=0
   do qq=1,mqmqa_data%nconst
      if(mqmqa_data%contyp(5,qq).ne.0) cycle
      k1=mqmqa_data%contyp(11,qq); k2=mqmqa_data%contyp(12,qq)
      k3=mqmqa_data%contyp(13,qq)
      if(c1.eq.c2) then
! AA/XY
         if(mqmqa_data%contyp(1,qq).ne.2) cycle
         if(k1.eq.c1 .and. ((k2.eq.a1 .and. k3.eq.a2) .or. &
              (k2.eq.a2 .and. k3.eq.a1))) then
            findquad=qq; return
         endif
      else
! AB/XX
         if(mqmqa_data%contyp(1,qq).ne.1 .or. mqmqa_data%contyp(3,qq).ne.-2) &
              cycle
         if(k3.eq.a1 .and. ((k1.eq.c1 .and. k2.eq.c2) .or. &
              (k1.eq.c2 .and. k2.eq.c1))) then
            findquad=qq; return
         endif
      endif
   enddo
   end function findquad
   double precision function zsp(qq,isp)
! coordination number of species isp in quad qq (first match in 11..14)
   integer qq,isp,kk
   zsp=one
   do kk=1,4
      if(mqmqa_data%contyp(10+kk,qq).eq.isp) then
         zsp=mqmqa_data%constoi(kk,qq); return
      endif
   enddo
   end function zsp
   subroutine addstoi(loksp,iel,ds)
! add ds to the stoichiometry of element iel in species loksp, and its mass
   integer loksp,iel,kk
   double precision ds
   do kk=1,size(splista(loksp)%ellinks)
      if(splista(loksp)%ellinks(kk).eq.iel) then
         splista(loksp)%stoichiometry(kk)=splista(loksp)%stoichiometry(kk)+ds
         splista(loksp)%mass=splista(loksp)%mass+ds*ellista(iel)%mass
         return
      endif
   enddo
   end subroutine addstoi
 end subroutine mqmqa_check_neutral

!/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\

!\addtotable subroutine mqmqa_quadbonds
!\begin{verbatim}
 subroutine mqmqa_quadbonds(index,values)
! This routine will return quad specifics
   implicit none
   integer index
   double precision values(*)
!\end{verbatim}
   integer i
!           (mqmqa_data%constoi(s2,s1),s2=1,4),trim(const(s1))
   do i=1,4
      values(i)=mqmqa_data%constoi(i,index)
   enddo
   if(values(3).eq.zero) then
! this is an A/X quadruplet, return FNNSNN factor
      i=mqmqa_data%contyp(5,index)
      if(i.le.0) then
         write(*,*)'3B error, no FNNSNN factor for quadruplet: ',index,i
      else
         values(3)=mqmqa_data%qfnnsnn(i)
      endif
   endif
   return
 end subroutine mqmqa_quadbonds

!/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\

!\addtotable subroutine mqmqa_addquads
!\begin{verbatim}
 subroutine mqmqa_addquads
! This routine will add missing quads using the pairs 
   implicit none
!\end{verbatim}
! mqmqa_data contain information needed for the liquid modeled with MQMQA
   write(*,*)'3B not implemented yet: mqmqa_addquads'
   gx%bmperr=4399
1000 continue
   return
 end subroutine mqmqa_addquads

!/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\

!\addtotable subroutine enter_species_property
!\begin{verbatim}
 subroutine enter_species_property(loksp,nspx,value)
! enter an extra species property for species loksp
   implicit none
   integer loksp,nspx
   double precision value
!\end{verbatim} %+
! this is illegal for species that are elements ...
   if(btest(splista(loksp)%status,SPEL) .or. &
        btest(splista(loksp)%status,SPVA)) then
!      write(*,*)'Illegal to set this for element species'
      gx%bmperr=4298
   elseif(.not.allocated(splista(loksp)%spextra)) then
      write(*,*)'3B this species has no allocated extra data'
      gx%bmperr=4399; goto 1000
   elseif(nspx.gt.size(splista(loksp)%spextra)) then
      write(*,*)'3B species has not sufficient extra data allocated ',nspx
      gx%bmperr=4399; goto 1000
   else
      splista(loksp)%spextra(nspx)=value
   endif
1000 continue
   return
 end subroutine enter_species_property

!/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\

!\addtotable subroutine set_uniquac_species
!\begin{verbatim}
 subroutine set_uniquac_species(loksp)
! set the status bit and allocates spexttra array
   implicit none
   integer loksp
!\end{verbatim}
! this is illegal for species that are elements ...
   if(btest(splista(loksp)%status,SPEL) .or. &
        btest(splista(loksp)%status,SPVA)) then
      gx%bmperr=4298
   else
      splista(loksp)%status=ibset(splista(loksp)%status,SPUQC)
      if(.not.allocated(splista(loksp)%spextra)) then
         allocate(splista(loksp)%spextra(2))
         splista(loksp)%spextra=one
      endif
   endif
1000 continue
   return
 end subroutine set_uniquac_species
 
!/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\

!\addtotable subroutine enter_material
!\begin{verbatim}
 subroutine enter_material(cline,last,nv,xknown,ceq)
! enter a material from a database
! called from user i/f
   implicit none
   integer last,nv
   character cline*(*)
   double precision xknown(*)
   type(gtp_equilibrium_data), pointer :: ceq
!\end{verbatim}
   integer nel,j1,j2,j3
   character material*72,database*72,selel(20)*2,ext*4,alloy(20)*2
   character majorel*2,ftype*1,bline*128,elnam*2
   double precision xalloy(20),rest,xxx,xxy
   logical byte
! these are saved for use in a subsequent call
   save selel,majorel,ftype,xalloy
!
   if(.not.btest(globaldata%status,GSNOPHASE)) then
! Ask for new alloy composition:
      if(ftype.eq.'Y') then
         rest=1.0D2
         bline='Mass % of '
      else
         rest=one
         bline='Mole fraction of '
      endif
      j2=len_trim(bline)+2
      do j1=1,noofel
         if(ellista(j1)%symbol.eq.majorel) cycle
         bline(j2:)=ellista(j1)%symbol
         xxy=xalloy(j1)
60       continue
         call gparrdx(bline,cline,last,xxx,xxy,'?Enter material')
         if(buperr.ne.0 .or. xxx.le.zero) then
            write(*,*)'3B Illegal value for composition'
            goto 60
         endif
         xalloy(j1)=xxx
         rest=rest-xxx
      enddo
   else
      ext='.TDB'
      call gparcx('Database: ',cline,last,1,database,' ','?Enter material')
! this extracts all element symbols from database
      call checkdb2(database,ext,nel,selel)
      if(gx%bmperr.ne.0) goto 1000
      write(kou,70)(selel(nv),nv=1,nel)
70    format('Elements: ',15(a2,', '))
! ask for major component
      call gparcx('Major element or material: ',cline,last,1,majorel,' ',&
           '?Enter material')
      call capson(majorel)
      do nv=1,nel
         if(majorel.eq.selel(nv)) goto 100
      enddo
      write(*,*)'3B No such element in the database'
      gx%bmperr=4399
      goto 1000
100   continue
      call gparcdx('Input in mass percent? ',cline,last,1,ftype,'Y',&
           '?Enter material')
      if(ftype.eq.'Y') then
         rest=1.0D2
         write(*,102)'mass percent'
      else
         rest=one
         write(*,102)'mole fractions'
      endif
102   format('Input expected in ',a/)
110   continue
      call gparcx('First alloying element:',cline,last,1,alloy(1),' ',&
           '?Enter material')
      nv=0
      call capson(alloy(1))
      do j1=1,nel
         if(alloy(1).eq.selel(j1)) goto 200
      enddo
      write(*,*)'3B No such element in database'
      goto 110
!-----
200   continue
      do j1=1,nv
         if(alloy(nv+1).eq.alloy(j1)) then
            write(*,*)'3B Alloying element already entered'
            goto 250
         endif
      enddo
      nv=nv+1
220   continue
      if(ftype.eq.'Y') then
         call gparrdx('Mass percent: ',cline,last,xalloy(nv),one,&
              '?Enter material')
         if(buperr.ne.0) then
            write(*,*)'Give a numeric value'; buperr=0
            goto 220
         endif
      else
         call gparrdx('Mole fraction: ',cline,last,xalloy(nv),1.0D-2,&
              '?Enter material')
         if(buperr.ne.0) then
            write(*,*)'Give a numeric value'; buperr=0
            goto 220
         endif
      endif
      if(xalloy(nv).le.zero) then
         write(*,*)'Composition must be positive!'
         goto 220
      endif
      rest=rest-xalloy(nv)
      if(rest.le.zero) then
         write(*,240)'zero!!'
240      format('Your major component composition is less than ')
         gx%bmperr=4399; goto 1000
      elseif(rest.le.5.0D-1) then
         write(*,240)'half the system!!'
      endif
250 continue
      if(nv.eq.1) then
         call gparcx('Second alloying element:',cline,last,1,alloy(2),' ',&
              '?Enter material')
         if(alloy(2).eq.'  ') goto 500
      elseif(nv.eq.2) then
         call gparcx('Third alloying element:',cline,last,1,alloy(3),' ',&
              '?Enter material')
         if(alloy(3).eq.'  ') goto 500
      else
         call gparcx('Next alloying element:',cline,last,1,&
              alloy(nv+1),' ','?Enter material')
         if(alloy(nv+1).eq.'  ') goto 500
      endif
      call capson(alloy(nv+1))
      do j1=1,nel
         if(alloy(nv+1).eq.selel(j1)) goto 200
      enddo
      write(*,*)'3B No such element in database'
      goto 250
!----------------------
! read the database including the major element
500   continue
!      write(*,505)'Comp: ',nv,(alloy(j1),xalloy(j1),j1=1,nv)
505   format(a,i2,2x,8(a2,F8.4,', '))
      nv=nv+1
      alloy(nv)=majorel
      xalloy(nv)=rest
!      write(*,505)'3B m1: ',nv,(alloy(j1),xalloy(j1),j1=1,nv)
      call readtdb(database,nv,alloy)
      if(gx%bmperr.ne.0) goto 1000
! order the amounts in xalloy in alphabetical order
      byte=.true.
      order: do while(byte)
         byte=.false.
         do j1=1,nv
            do j2=j1+1,nv
               if(alloy(j1).gt.alloy(j2)) then
                  byte=.true.
                  elnam=alloy(j1)
                  alloy(j1)=alloy(j2)
                  alloy(j2)=elnam
                  xxx=xalloy(j1)
                  xalloy(j1)=xalloy(j2)
                  xalloy(j2)=xxx
!                  write(*,505)'3B m1: ',nv,(alloy(j3),xalloy(j3),j3=1,nv)
                  cycle order
               endif
            enddo
         enddo
      enddo order
! these are saved until another enter material command
      do j1=1,nv
         xknown(j1)=xalloy(j1)
      enddo
!      write(*,505)'3B m2: ',nv,(alloy(j1),xknown(j1),j1=1,nv)
510   format('3B em: ',10(a2,F6.3,1x))
   endif
!----------------------------------
! set conditions for composition (replace major by N=1)
   bline=' '
   j2=len_trim(bline)+2
   do j1=1,nv
      if(alloy(j1).eq.majorel) cycle
      if(ftype.eq.'Y') then
         bline(j2:)='W%('//trim(alloy(j1))//')='
      else
         bline(j2:)='X('//trim(alloy(j1))//')='
      endif
      j2=len_trim(bline)+1
      call wrinum(bline,j2,10,0,xalloy(j1))
      j2=j2+2
   enddo
   bline(j2:)=' N=1 '
   j2=len_trim(bline)+2
   write(*,*)'3B em: ',trim(bline)
! set_condition will increment j1
   j1=1
   call set_condition(bline,j1,ceq)
1000 continue
   return
 end subroutine enter_material

!/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\

!\addtotable subroutine delete_all_conditions
!\begin{verbatim}
 subroutine delete_all_conditions(mode,ceq)
! deletes the (circular) list of conditions in an equilibrium
! it also deletes any experiments
! if mode=1 the whole equilibrium is removed, do not change phase status
! because the phase_varres records have been deallocated !!!
! I am not sure it releases any memory though ...
   implicit none
   integer mode
   type(gtp_equilibrium_data), pointer :: ceq
!\end{verbatim}
   type(gtp_condition), pointer :: last,current,next
   integer iph,ics,lokcs
!
!   write(*,*)'3B deleting conditions and experiments',trim(ceq%eqname)
   last=>ceq%lastcondition
   do while(associated(last))
      next=>last%next
      do while(.not.associated(next,last))
         current=>next
         next=>current%next
! if mode=0 then the equilibrium is not deleted, just the conditions
         if(mode.eq.0 .and. current%active.eq.0) then
! if condition is active and that a phase is fix change the phase status!!
! A fix phase has a negative statevariable-id
            iph=-current%statvar(1)%statevarid
!            write(*,*)'3B Active condition: ',iph
            if(iph.gt.0) then
!               write(*,*)'3B rest status for phase: ',iph
               ics=current%statvar(1)%compset
110            continue
               if(phasetuple(iph)%compset.ne.ics) then
                  iph=phasetuple(iph)%nextcs
                  if(iph.gt.0) goto 110
! this composition set does not exist
                  gx%bmperr=4399; goto 1000
               else
                  lokcs=phasetuple(iph)%lokvares
! set the phase status to entered and unknown
!                  write(*,*)'3B remove phase condition: ',iph,ics,lokcs
                  ceq%phase_varres(lokcs)%phstate=0
               endif
            endif
!         else
!            write(*,*)'3B inactive condition: ',current%statvar(1)%statevarid
         endif
         deallocate(current)
      enddo
!      write(*,*)'3B last condition'
      if(mode.eq.0 .and. last%active.eq.0) then
! if condition is active and that a phase is fix change the phase status!!
! A fix phase has a negative statevariable-id
         iph=-last%statvar(1)%statevarid
!         write(*,*)'3B Active condition: ',iph
         if(iph.gt.0) then
!            write(*,*)'3B restore status for phase: ',iph
            ics=last%statvar(1)%compset
120         continue
            if(phasetuple(iph)%compset.ne.ics) then
               iph=phasetuple(iph)%nextcs
               if(iph.gt.0) goto 120
! this composition set does not exist
               gx%bmperr=4399; goto 1000
            else
               lokcs=phasetuple(iph)%lokvares
! set the phase status to entered and stable (not fix)
!               write(*,*)'3B change phase status: ',iph,ics,lokcs
               ceq%phase_varres(lokcs)%phstate=phentstab
!               write(*,*)'3B new phase status: ',&
!                    ceq%phase_varres(lokcs)%phstate
            endif
         endif
      endif
!      write(*,*)'3B deallocate last condition'
      deallocate(last)
!      write(*,*)'3B last condition deallocated'
   enddo
   nullify(ceq%lastcondition)
!------------------------------
! same for experiments (no fix phases)
   last=>ceq%lastexperiment
   do while(associated(last))
      next=>last%next
      do while(.not.associated(next,last))
         current=>next
         next=>current%next
         deallocate(current)
      enddo
      deallocate(last)
   enddo
   nullify(ceq%lastexperiment)
! same for experiments ...
1000 continue
! mark conditions and current result may not be compatible
   ceq%status=ibset(ceq%status,EQINCON)
   return
 end subroutine delete_all_conditions

!/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\

!\addtotable subroutine delete_equilibria
!\begin{verbatim}
 subroutine delete_equilibria(name,ceq)
! deletes equilibria (needed when repeated step/map)
! name can be an abbreviation line "_MAP*"
! deallocates all data.  Minimal checks ... one cannot delete "ceq"
   implicit none
   character name*(*)
   type(gtp_equilibrium_data), pointer :: ceq
!\end{verbatim}
   type(gtp_equilibrium_data), pointer :: curceq
   type(gtp_condition), pointer :: lastcond,pcond,qcond
   integer cureq,ieq,ik,novarres,ipv,ndel
!
   cureq=ceq%eqno
!   write(*,*)'In delete_equilibria ',cureq,trim(name)
   ik=index(name,'*')-1
   if(ik.lt.0) ik=min(24,len(name))
   novarres=highcs
   ndel=0
!   write(*,*)'3B delete equilibria: ',eqfree-1,highcs,csfree
   eqloop: do ieq=eqfree-1,2,-1
! we cannot have "holes" in the free list??  NO! Delete from the end...
      if(ieq.eq.cureq) exit eqloop
      if(eqlista(ieq)%eqname(1:ik).ne.name(1:ik)) exit eqloop
!      write(*,*)'3B Deleting equil: ',trim(eqlista(ieq)%eqname),ieq
      eqlista(ieq)%eqname=' '
      deallocate(eqlista(ieq)%complist)
      deallocate(eqlista(ieq)%compstoi)
      deallocate(eqlista(ieq)%invcompstoi)
      deallocate(eqlista(ieq)%cmuval)
!
! the next line should be removed when highcs implemented
!      novarres=csfree-1
!      write(*,*)'3B deallocationg phase_varres'
      do ipv=1,novarres
! it can happen a phase_varres record is not allocated when previous errors
! 
         if(.not.allocated(eqlista(ieq)%phase_varres(ipv)%yfr)) cycle
         deallocate(eqlista(ieq)%phase_varres(ipv)%yfr)
! with map 17 error here because not allocated, skip if not allocated
         if(.not.allocated(eqlista(ieq)%phase_varres(ipv)%constat)) cycle
         deallocate(eqlista(ieq)%phase_varres(ipv)%constat)
! skip also if this is not allocated
         if(.not.allocated(eqlista(ieq)%phase_varres(ipv)%mmyfr)) cycle
! If all prevous allocated I hope these will not cause errors ....
         deallocate(eqlista(ieq)%phase_varres(ipv)%mmyfr)
         eqlista(ieq)%phase_varres(ipv)%status2=&
              ibclr(eqlista(ieq)%phase_varres(ipv)%status2,CSDEFCON)
         deallocate(eqlista(ieq)%phase_varres(ipv)%sites)
         deallocate(eqlista(ieq)%phase_varres(ipv)%listprop)
         deallocate(eqlista(ieq)%phase_varres(ipv)%gval)
         deallocate(eqlista(ieq)%phase_varres(ipv)%dgval)
         deallocate(eqlista(ieq)%phase_varres(ipv)%d2gval)
! do not deallocate explicitly disfra as it is another phase_varres record ...
      enddo
      deallocate(eqlista(ieq)%phase_varres)
      deallocate(eqlista(ieq)%eq_tpres)
!      write(*,*)'3B Deallocating svfunres for equilibrium:',trim(name)
      deallocate(eqlista(ieq)%svfunres)
! this deletes the conditions and experiments (if any)
      curceq=>eqlista(ieq)
      call delete_all_conditions(1,curceq)
      if(gx%bmperr.ne.0) then
         write(kou,800)gx%bmperr,ieq
800      format(' *** Error ',i6,' deleting equilibrium ',i5)
         gx%bmperr=0
      endif
      ndel=ndel+1
      eqfree=eqfree-1
   enddo eqloop
! we have deleted all equilibria until ieq+1
   if(ocv()) write(*,900)ieq+1,eqfree
   if(ndel.gt.0) write(*,900)ndel,eqfree-1
900 format('3B Deleted ',i3,' equilibria.  First free ',i3)
   eqfree=ieq+1
1000 continue
   return
 end subroutine delete_equilibria

!/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\

!\addtotable subroutine copy_equilibrium
!\begin{verbatim}
 subroutine copy_equilibrium(neweq,name,ceq)
! creates a new equilibrium which is a copy of ceq.  
   implicit none
   character name*(*)
   type(gtp_equilibrium_data), pointer ::neweq,ceq
!\end{verbatim} %+
   integer number
   call copy_equilibrium2(neweq,number,name,ceq)
1000 continue
   return
 end subroutine copy_equilibrium

!/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\

!\addtotable subroutine copy_equilibrium2
!\begin{verbatim} %-
 subroutine copy_equilibrium2(neweq,number,name,ceq)
! creates a new equilibrium which is a copy of ceq. THIS IS STILL USED !! ??
! Allocates arrayes for conditions,
! components, phase data and results etc. from equilibrium ceq
! returns a pointer to the new equilibrium record
! THIS CAN PROBABLY BE SIMPLIFIED, especially phase_varres array can be
! copied as a whole, not each record structure separately ... ???
   implicit none
   character name*(*)
   integer number
   type(gtp_equilibrium_data), pointer ::neweq,ceq
!\end{verbatim}
   type(gtp_condition), pointer :: oldcond,lastcond
   type(gtp_condition), pointer :: newcond1,newcond2
   type(gtp_condition), pointer :: bugcond
   character name2*64
   integer ieq,ipv,jz,iz,jl,jk,novarres,oldeq
   logical okname
!
!   write(*,*)'In copy_equilibrium2',trim(name),eqfree
   nullify(neweq)
   if(.not.allowenter(3)) then
!      write(*,*)'3B Not allowed to copy or enter equilibria'
      gx%bmperr=4153; goto 1000
   endif
!   write(*,*)'3B allow enter OK'
! not allowed to enter equilibria if there are no phases
!   if(btest(globaldata%status,GSNOPHASE)) then
!      write(*,*)'3B Meaningless to copy equilibria with no phase data'
!      gx%bmperr=7777; goto 1000
!   endif
! equilibrium names starting with _ are automatically created by mapping
! and in some other cases.
   if(name(1:1).eq.'_') then
      name2=name(2:)
      jk=1
   elseif(name(1:1).eq.' ') then
      write(*,*)'A name must start with a letter'
      gx%bmperr=4284; goto 1000
   else
      name2=name
      jk=0
   endif
   call capson(name2)
!   write(*,*)'3B Entering copy equilibria: ',name2,jk
! program crashed with this construction
!   if(.not.proper_symbol_name(name2,0)) then
   okname=proper_symbol_name(name2,0)
   if(.not.okname) then
! the name must start with a letter A-Z and contain letters, numbers and _
      gx%bmperr=4122
      goto 1000
   endif
!   write(*,*)'3B name check ok: ',jk
! remove initial "_" used for automatically created equilibria
   if(jk.eq.1) then
! changing this cause a lot of trouble ... but I do not understand
      name2='_'//name2
!      name2=name2(2:)
   endif
! check if name already used
!   write(*,*)'3B check if name unique: ',name2
   call findeq(name2,ieq)
   if(gx%bmperr.eq.0) then
      gx%bmperr=4123
      goto 1000
   else
! reset error code
      gx%bmperr=0
   endif
!   write(*,*)'3B check if name unique: ',eqfree
   if(eqfree.le.maxeq) then
      ieq=eqfree
      eqfree=eqfree+1
   else
!      write(*,*)'Too many equilibrium required, increase dimension',eqfree
      gx%bmperr=4283; goto 1000
   endif
   number=ieq
   if(ieq.eq.1) then
!      write(*,*)'Cannot copy to default equilibria'
      gx%bmperr=4285; goto 1000
   endif
!   write(*,*)'3B copy eq',eqfree,maxeq,ieq
! allocate data arrayes in equilibrium record
   eqlista(ieq)%nexteq=0
   eqlista(ieq)%eqname=name2
   eqlista(ieq)%eqno=ieq
! do not copy comment but set it to blanks
   eqlista(ieq)%comment=' '
! component list and matrix, if second or higher equilibrium copy content
!   write(*,*)'3B: copyeq 1A: ',maxel,noofel
   allocate(eqlista(ieq)%complist(noofel))
   allocate(eqlista(ieq)%compstoi(noofel,noofel))
   allocate(eqlista(ieq)%invcompstoi(noofel,noofel))
   allocate(eqlista(ieq)%cmuval(noofel))
!   write(*,*)'3B: copyeq 1B: ',noofel
! careful here because FIRSTEQ has other dimensions than the other
   do jl=1,noofel
      eqlista(ieq)%complist(jl)=ceq%complist(jl)
      eqlista(ieq)%cmuval(jl)=ceq%cmuval(jl)
      do jk=1,noofel
         eqlista(ieq)%compstoi(jk,jl)=ceq%compstoi(jk,jl)
         eqlista(ieq)%invcompstoi(jk,jl)=ceq%invcompstoi(jk,jl)
      enddo
   enddo
   oldeq=ceq%eqno
! what about the weight?
   eqlista(ieq)%weight=ceq%weight
!   write(*,*)'3B copyeq 1: ',ceq%weight,eqlista(ieq)%weight
   do jl=1,noofel
      eqlista(ieq)%complist(jl)%splink=eqlista(oldeq)%complist(jl)%splink
      eqlista(ieq)%complist(jl)%phlink=firsteq%complist(jl)%phlink
      eqlista(ieq)%complist(jl)%status=firsteq%complist(jl)%status
      if(firsteq%complist(jl)%phlink.gt.0) then
! only if there is a defined reference state
         eqlista(ieq)%complist(jl)%refstate=firsteq%complist(jl)%refstate
         eqlista(ieq)%complist(jl)%tpref=firsteq%complist(jl)%tpref
         eqlista(ieq)%complist(jl)%chempot=zero
         do jk=1,noofel
            eqlista(ieq)%compstoi(jl,jk)=firsteq%compstoi(jl,jk)
            eqlista(ieq)%invcompstoi(jl,jk)=firsteq%invcompstoi(jl,jk)
         enddo
         if(.not.allocated(eqlista(ieq)%complist(jl)%endmember)) then
            iz=size(firsteq%complist(jl)%endmember)
            allocate(eqlista(ieq)%complist(jl)%endmember(iz))
            eqlista(ieq)%complist(jl)%endmember=firsteq%complist(jl)%endmember
         endif
      else
         eqlista(ieq)%complist(jl)%refstate=firsteq%complist(jl)%refstate
      endif
   enddo
! these records keep calculated values of G and derivatives for each phase
! For phase lokph the index to phase_varres is in phlista(lokph)%cslink
! For phase lokph the index to phase_varres is in phlista(lokph)%linktocs(ics)
! for ieq>1 allocate the current number of phase_varres records plus 10
! for extra composition sets added later
! 170524: It seems that phase_varres for disordered fraction sets are not
!          included in novarres in novarres or highcs!!
! BEWARE: allocation: calculating with one phase with 8 composition sets
! and disordered fractions sets !!!
   if(oldeq.eq.1) then
! the first equilibria has many phase_varres record as we do not what system
! we will have.  If we copy that we create as many varres as in the enter_equil
      iz=2*noofph+2*noofel+10
   else
! When we copy other equilibria we copy the same number as in the origin
      iz=size(ceq%phase_varres)
   endif
   allocate(eqlista(ieq)%phase_varres(iz))
!   write(*,*)'3B copy_equil allocates: ',oldeq,ieq,iz,highcs,csfree
! now copy the current content of ceq%phase_varres to this equilibrium
! note, the SELECT_ELEMENT_REFERENCE phase has phase number 0
! and phase_varres index 1, the number of phase_varres records is not the
! same as number of phases ....
!
! strange error here running STEP on bigfcc4: crash with message:
! Index "3" of dimension 1 of array "eqlista" above upper bound of 2
!   write(*,*)'3B 3737:',novarres,ieq,oldeq,size(eqlista(oldeq)%phase_varres)
! Ahhhh, there are 2 phase_varres records for each phase because of 
! disordered fraction set, one for the ordered with 33 y-fractions, one for
! the disordered with 8 y-fractions.  
! A simple dimensioning problem: 1 phase, 8 compsets, disordered fracset
! requires 17 phase_varres.  Before the "max" above I had dimensioned for 2
! BEWARE: I am not sure novarres is correct ...
!   copypv: do ipv=1,min(novarres+3,size(ceq%phase_varres))
!   copypv: do ipv=1,novarres
! THIS CREATED ALL TROUBLE ... I did not copy all varres records used!!
   copypv: do ipv=1,iz
      eqlista(ieq)%phase_varres(ipv)=eqlista(oldeq)%phase_varres(ipv)
! in matsmin nprop seemed suddenly to be zero in copied equilibria ....
!      write(*,*)'3B copyeq 2: ',ieq,ipv,eqlista(ieq)%phase_varres(ipv)%nprop
! Bug 170524 ... disordered phase_varres had no 
!      write(*,833)'3B copyeq: ',oldeq,ipv,novarres,&
!           eqlista(oldeq)%phase_varres(ipv)%disfra%varreslink,&
!           eqlista(ieq)%phase_varres(ipv)%disfra%varreslink
833 format(a,2i3,i5,2i3,10i5)
   enddo copypv
900 continue
!   write(*,*)'3B To copy conditions:'
! copy conditions (and experiments) !!!
   lastcond=>eqlista(oldeq)%lastcondition
   if(associated(lastcond)) then
      jz=1
      call copy_condition(eqlista(ieq)%lastcondition,lastcond)
!      write(*,770)'3B cc1: ',jz,lastcond%prescribed,&
!           eqlista(ieq)%lastcondition%prescribed
      newcond1=>eqlista(ieq)%lastcondition
      bugcond=>newcond1
      oldcond=>lastcond%next
      do while(.not.associated(oldcond,lastcond))
         jz=jz+1
         newcond2=>newcond1
         call copy_condition(newcond1%next,oldcond)
         newcond1=>newcond1%next
!         write(*,770)'3B cc2: ',jz,oldcond%prescribed,newcond1%prescribed
770      format(a,i2,6(1pe12.4))
         newcond1%previous=>newcond2
         oldcond=>oldcond%next
      enddo
      newcond1%next=>bugcond
!      write(*,*)'3B Copied all condition',jz
   else
      nullify(eqlista(ieq)%lastcondition)
   endif
! copy experiments) ... later
!
   nullify(eqlista(ieq)%lastexperiment)
!
! copy TPfuns and symbols and current values
!   write(*,*)'3B Copy tpval arrays'
   eqlista(ieq)%tpval=ceq%tpval
   allocate(eqlista(ieq)%eq_tpres(maxtpf))
!   write(*,*)'3B allocated tpres arrays'
   eqlista(ieq)%eq_tpres=ceq%eq_tpres
   allocate(eqlista(ieq)%svfunres(maxsvfun))
!   write(*,*)'3B allocated svfunres arrays'
   eqlista(ieq)%svfunres=ceq%svfunres
! copy convergence criteria
   eqlista(ieq)%xconv=ceq%xconv
   eqlista(ieq)%gdconv(1)=ceq%gdconv(1)
   eqlista(ieq)%gdconv(2)=ceq%gdconv(2)
! woops ... this is still used
!   stop 'old copy_equilibrium ... we should never be here'
   eqlista(ieq)%maxiter=ceq%maxiter
!   write(*,*)'3B finished copy equilibrium',ieq
   eqlista(ieq)%eqno=ieq
   neweq=>eqlista(ieq)
! status word is initiated to zero, no need to copy?? Maybe EQMIXED?
!   write(*,*)'3B copy_eq: ',neweq%status,ceq%status
!   write(*,*)'3B Assigned pointer to new equilibrium',neweq%eqno
1000 continue
!   write(*,*)'3B exit copy_equilibrium'
   return
 end subroutine copy_equilibrium2 !csfree

!/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\

!\addtotable subroutine copy_condition
!\begin{verbatim}
 subroutine copy_condition(newrec,oldrec)
! Creates a copy of the condition record "oldrec" and returns a link
! to the copy in newrec.  The links to "next/previous" are nullified
   implicit none
   type(gtp_condition), pointer :: oldrec
   type(gtp_condition), pointer :: newrec
!\end{verbatim}
!   write(*,*)' *** In copy_condition:         ',oldrec%prescribed
   allocate(newrec)
!   write(*,*)' *** Allocated'
   newrec=oldrec
!   write(*,*)' *** Copied old condition to new',newrec%prescribed
1000 continue
   return
 end subroutine copy_condition

!/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\

!\addtotable integer function newhighcs
!\begin{verbatim}
 integer function newhighcs(reserved)
! updates highcs and arranges csfree to be in sequential order
! highcs is the higest used varres record before the last reservation
! or release of a record.  release is TRUE if a record has been released 
! csfree is the beginning of the free list of varres records.
   implicit none
   logical reserved
!\end{verbatim}
   integer high,lok,free,prev
! Do not be smart, go through the whole array
! in all used varres record the %nextfree is zero
   high=0
   free=0
   do lok=1,size(firsteq%phase_varres)
      if(firsteq%phase_varres(lok)%nextfree.eq.0) then
         high=lok
      elseif(free.eq.0) then
! we have the first record belonging to the free list
         free=lok
         prev=lok
      else
         firsteq%phase_varres(prev)%nextfree=lok
         prev=lok
      endif
   enddo
! verification ??
   prev=2*noofph+2
!   write(*,*)'3B high and free: ',high,free,reserved,highcs,csfree
!   write(*,110)(firsteq%phase_varres(lok)%nextfree,lok=free,prev)
110 format(12(i6))   
!   write(*,120)free,csfree,high,&
!        (firsteq%phase_varres(lok)%nextfree,lok=free,high)
120 format('3B cs: ',3i5,(14i4))
   newhighcs=high
   csfree=free
!   write(*,*)'3B in newhighcs: ',csfree,highcs
1000 continue
 end function newhighcs

!/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\

!\addtotable init_phlista
!\begin{verbatim}
 subroutine init_phlista(nyfas)
! inititates all data in a new phase, attempt to make make NEW work better
! It has not helped with the convergence problems repeating calculating step1 
   integer nyfas
!\end{verbatim}
!   write(*,*)'Initate phase data ',nyfas
   phlista(nyfas)%models=' '
   phlista(nyfas)%phletter=' '
   phlista(nyfas)%status1=0
   phlista(nyfas)%alphaindex=0
   phlista(nyfas)%noofcs=0
   phlista(nyfas)%nooffs=0
   nullify(phlista(nyfas)%additions)
   nullify(phlista(nyfas)%ordered)
   nullify(phlista(nyfas)%disordered)
   phlista(nyfas)%noemr=0
   phlista(nyfas)%ndemr=0
! these are allocatable arrays
!   nullify(phlista(nyfas)%oendmemarr)
!   nullify(phlista(nyfas)%dendmemarr)
   phlista(nyfas)%noofsubl=0
   phlista(nyfas)%tnooffr=0
! this is an array with 9 elements
   phlista(nyfas)%linktocs=0
! ignore nooffr and constitlist as allocateble arrays   
   phlista(nyfas)%i2slx=0
! That are all data in a phlista record
1000 continue
   return
 end subroutine init_phlista

!/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\

!\addtotable cationswith_valencies(newcat,spix)
!\begin{verbatim}
 subroutine cationswith_valencies(newcat,spix,name)
! saves species index of every distinct cation; one element may map to
! several cations when valencies differ (e.g. U+ and U2 -> different cations).
! 2026-05-10 redesign: records ALL cation species (was: only first per call),
!   and populates cat2el so mass balance / printout can recover the element.
   integer newcat, spix(*)
!\end{verbatim}
   integer i,k,elalpha,curspix
   character*(*) name
! mqmqanend is a global variable with the number of cations registered so far.
! cat2species(k)  -> species index of cation k
! cat2el(k)       -> alphabetical element index of cation k
! For a cross-quad the routine is called with newcat=2 cation species; loop
! over both so multivalent elements record every distinct cation species.
   write(*,*)'3B allocating cations',newcat,spix(1),spix(2)
!
   cation_loop: do k=1,newcat
      curspix=spix(k)
      if(curspix.le.0) cycle cation_loop
! reject duplicates so each cation species shows up at most once
      if(allocated(mqmqa_data%cat2species)) then
         do i=1,mqmqanend
            if(curspix.eq.mqmqa_data%cat2species(i)) cycle cation_loop
         enddo
      endif
! resolve element of cation: a cation species has a single (non-anion) element
      elalpha=ellista(splista(curspix)%ellinks(1))%alphaindex
! append (initialize on first visit)
      if(.not.allocated(mqmqa_data%cat2species)) then
         mqmqa_data%cat2species=[curspix]
         mqmqa_data%cat2el=[elalpha]
      else
         mqmqa_data%cat2species=[mqmqa_data%cat2species,curspix]
         mqmqa_data%cat2el=[mqmqa_data%cat2el,elalpha]
      endif
      mqmqanend=mqmqanend+1
      write(*,10)curspix,elalpha,trim(name)
10    format('3B >>>>>> add cation as species: ',i3,' (el alpha ',i3,'), ',a)
   enddo cation_loop
   if(allocated(mqmqa_data%cat2species)) then
      write(*,210)size(mqmqa_data%cat2species),mqmqa_data%cat2species
   endif
210 format('3B >>>>>>>>> cat2species: ',i3,': ',10i3)
900 return
 end subroutine cationswith_valencies

!/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\

