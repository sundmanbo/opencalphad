!
! gtp3EP.F90 included in gtp3.F90
! Claude 2026.11.28: reading a PyCalphad XML database file
!
! The PyCalphad XML format (written by pycalphad 0.11) has a root tag
! <Database> and tags ChemicalElement, Species, Phase with nested Model,
! ConstituentArray, Site, Constituent, Parameter, Order, Interval etc.
! Values are often given as text between tags, like <Order>0</Order>,
! which is not used in XTDB files, so a small general XML parser is used
! here which builds a tree of all tags with their attributes and text.
!
! The data are entered in OC by the same routines as used for XTDB files
! (gtp3EY.F90): enter_phase, xtdb_enter_parameter, xtdb_store_tpfun.
!
! Limitations (2026.11.28):
! - Only one MQMQA phase, other MQMQA phases are skipped (FactSage and
!   PyCalphad databases may have copies of the liquid as composition sets)
! - MQMQA ions must be single elements with one charge
! - MQMQA excess parameters (MQMX) only for binary cation or anion systems
!
!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!

!\begin{verbatim}
  logical function is_pycalphad_file(filename)
! Claude 2026.11.28: returns TRUE if the file has a <Database tag in the
! first lines, i.e. a PyCalphad XML file rather than an XTDB file
    implicit none
    character*(*) filename
!\end{verbatim}
    character line*512
    integer lu,nl
    is_pycalphad_file=.false.
    open(newunit=lu,file=filename,status='old',form='formatted',err=1000)
    do nl=1,20
       read(lu,'(a)',end=900,err=900)line
       if(index(line,'<XTDB').gt.0) goto 900
       if(index(line,'<Database').gt.0) then
          is_pycalphad_file=.true.
          goto 900
       endif
    enddo
900 continue
    close(lu)
1000 continue
    return
  end function is_pycalphad_file

!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!\/!

!\begin{verbatim}
  subroutine pycalphad_read(filename,nel,el)
! Claude 2026.11.28: read a PyCalphad XML database
! If nel=0 the elements in the file are returned in el and nel
! Otherwise the elements el(1..nel) are selected and the data entered in OC
    implicit none
    character*(*) filename
    integer nel
    character*2 el(*)
!\end{verbatim}
! the XML tree
    type xnode
       character(len=:), allocatable :: name,attr,text
       integer parent,child,last,next
    end type xnode
    type(xnode), allocatable :: nd(:),ndtmp(:)
    integer nn
! map from PyCalphad Id to OC name for elements and species
    integer, parameter :: maxmap=500
    character*32 mapid(maxmap),mapoc(maxmap),mapel(maxmap)
    logical mapok(maxmap)
    integer nmap
! helper TP functions for non-integer powers of T
    integer, parameter :: maxpow=20
    double precision powval(maxpow)
    integer npow
! MQMQA data
    integer, parameter :: maxq=200
    character*24 qname(maxq),qcat(2,maxq),qan(2,maxq)
    double precision qz(4,maxq)
    integer nq,ncat(maxq),nan(maxq),nend,lastq
    logical qhasg(maxq)
    logical mqmqadone,lnt
! various
    character(len=:), allocatable :: buf,line,tag,val,expr,pid,text
    character name1*24,phtype*1,model*24,more*4,ch1*1,ocname*32
    character*24 const(maxconst)
    character*2 els(10)
    double precision sites(maxsubl),coef(10),xxx,charge
    integer knr(maxsubl),nsl,iroot,ip,jp,kp,i,j,k,n,m,lu,ios,nsel,iph,ics,lokph
    integer nc,emodel,nr
    logical warning,skip
    character*24 sitid(maxsubl)
!
    nn=0; nmap=0; npow=0; nq=0; mqmqadone=.false.; lnt=.false.
    qhasg=.false.; lastq=0
    nend=-100
! read the whole file into buf, newlines replaced by spaces
    open(newunit=lu,file=filename,status='old',form='formatted',&
         iostat=ios)
    if(ios.ne.0) then
       write(*,*)'3EP cannot open ',trim(filename)
       gx%bmperr=4399; goto 1000
    endif
    allocate(character(len=4096) :: line)
    buf=' '
    do while(.true.)
       read(lu,'(a)',iostat=ios)line
       if(ios.ne.0) exit
       buf=buf//' '//trim(line)
    enddo
    close(lu)
    call xmltree
    iroot=0
    do i=1,nn
       if(nd(i)%name.eq.'Database') then
          iroot=i; exit
       endif
    enddo
    if(iroot.eq.0) then
       write(*,*)'3EP no <Database> tag in ',trim(filename)
       gx%bmperr=4399; goto 1000
    endif
!----------------------------------- only the elements
    if(nel.eq.0) then
       i=nd(iroot)%child
       do while(i.gt.0)
          if(nd(i)%name.eq.'ChemicalElement') then
             nel=nel+1
             el(nel)=getatt2(i,'id')
             call capson(el(nel))
          endif
          i=nd(i)%next
       enddo
       goto 1000
    endif
    nsel=nel
    do i=1,nsel
       call capson(el(i))
    enddo
    write(*,10)trim(filename),(el(i),i=1,nsel)
10  format('3EP reading PyCalphad XML file ',a/'Selected elements: ',20(a,1x))
!----------------------------------- elements
    i=nd(iroot)%child
    do while(i.gt.0)
       if(nd(i)%name.eq.'ChemicalElement') call pyelement(i)
       if(gx%bmperr.ne.0) goto 1000
       i=nd(i)%next
    enddo
!----------------------------------- species
    i=nd(iroot)%child
    do while(i.gt.0)
       if(nd(i)%name.eq.'Species') call pyspecies(i)
       i=nd(i)%next
    enddo
!----------------------------------- phases and their parameters
    i=nd(iroot)%child
    do while(i.gt.0)
       if(nd(i)%name.eq.'Phase') call pyphase(i)
       if(gx%bmperr.ne.0) then
          write(*,*)'3EP error ',gx%bmperr,' for phase ',getatt2(i,'id')
          gx%bmperr=0
       endif
       i=nd(i)%next
    enddo
! the reference for all parameters, entered after the parameters as for XTDB
    call xtdb_enter_bibitem('PYCALPHAD','Converted from PyCalphad XML file '//&
         trim(filename))
1000 continue
    return
!
  contains
!
!==========================================================================
! XML parser: builds the tree nd(1..nn) from buf
!
    subroutine xmltree
      integer cur,ib,ie,lb,new,iq
      logical selfclosed
      character(len=:), allocatable :: tagtext,tname
      cur=0
      allocate(nd(1000))
      lb=len_trim(buf)
      ib=1
      do while(ib.le.lb)
         if(buf(ib:ib).eq.'<') then
            if(buf(ib:ib+1).eq.'<?') then
               ie=index(buf(ib:),'?>')
               if(ie.le.0) exit
               ib=ib+ie+1; cycle
            elseif(buf(ib:ib+3).eq.'<!--') then
               ie=index(buf(ib:),'-->')
               if(ie.le.0) exit
               ib=ib+ie+2; cycle
            elseif(buf(ib:ib+1).eq.'</') then
               ie=index(buf(ib:),'>')
               if(ie.le.0) exit
               if(cur.gt.0) cur=nd(cur)%parent
               ib=ib+ie; cycle
            endif
! a start tag, find the > outside quotes
            ie=ib+1; iq=0
            do while(ie.le.lb)
               if(buf(ie:ie).eq.'"') iq=1-iq
               if(iq.eq.0 .and. buf(ie:ie).eq.'>') exit
               ie=ie+1
            enddo
            tagtext=buf(ib+1:ie-1)
            selfclosed=.false.
            n=len_trim(tagtext)
            if(n.gt.0) then
               if(tagtext(n:n).eq.'/') then
                  selfclosed=.true.; tagtext=tagtext(1:n-1)
               endif
            endif
            tagtext=adjustl(tagtext)
            n=index(tagtext//' ',' ')
            tname=tagtext(1:n-1)
            new=newnode(cur)
            nd(new)%name=tname
            nd(new)%attr=' '//trim(tagtext(n:))//' '
            if(.not.selfclosed) cur=new
            ib=ie+1
         else
! text between tags
            ie=index(buf(ib:),'<')
            if(ie.le.0) then
               ie=lb+1
            else
               ie=ib+ie-1
            endif
            if(cur.gt.0) then
               if(len_trim(buf(ib:ie-1)).gt.0) &
                    nd(cur)%text=trim(nd(cur)%text)//' '//&
                    trim(adjustl(buf(ib:ie-1)))
            endif
            ib=ie
         endif
      enddo
    end subroutine xmltree
!
    integer function newnode(par)
      integer par
      if(nn.ge.size(nd)) then
         allocate(ndtmp(2*size(nd)))
         ndtmp(1:nn)=nd(1:nn)
         call move_alloc(ndtmp,nd)
      endif
      nn=nn+1
      nd(nn)%name=' '; nd(nn)%attr=' '; nd(nn)%text=' '
      nd(nn)%parent=par; nd(nn)%child=0; nd(nn)%last=0; nd(nn)%next=0
      if(par.gt.0) then
         if(nd(par)%child.eq.0) then
            nd(par)%child=nn
         else
            nd(nd(par)%last)%next=nn
         endif
         nd(par)%last=nn
      endif
      newnode=nn
    end function newnode
!
! value of attribute key of node inode, ' ' if not present
    function getatt2(inode,key) result(value)
      integer inode
      character*(*) key
      character(len=:), allocatable :: value
      integer ia,ie
      value=' '
      ia=index(nd(inode)%attr,' '//key//'="')
      if(ia.le.0) return
      ia=ia+len(key)+3
      ie=index(nd(inode)%attr(ia:),'"')
      if(ie.le.0) return
      value=nd(inode)%attr(ia:ia+ie-2)
    end function getatt2
!
! first child of inode with name, 0 if none
    integer function child(inode,name)
      integer inode
      character*(*) name
      integer jj
      child=0
      if(inode.le.0) return
      jj=nd(inode)%child
      do while(jj.gt.0)
         if(nd(jj)%name.eq.name) then
            child=jj; return
         endif
         jj=nd(jj)%next
      enddo
    end function child
!
! next sibling of inode with the same name, 0 if none
    integer function nextsame(inode)
      integer inode
      integer jj
      nextsame=0
      jj=nd(inode)%next
      do while(jj.gt.0)
         if(nd(jj)%name.eq.nd(inode)%name) then
            nextsame=jj; return
         endif
         jj=nd(jj)%next
      enddo
    end function nextsame
!
    double precision function rval(text,default)
      character*(*) text
      double precision default
      integer ios2
      rval=default
      if(len_trim(text).eq.0) return
      read(text,*,iostat=ios2)rval
      if(ios2.ne.0) rval=default
    end function rval
!
! OC name for a PyCalphad Id, ' ' if not selected or unknown
    function ocid(pyid) result(oc)
      character*(*) pyid
      character(len=:), allocatable :: oc
      integer jj
      oc=' '
      do jj=1,nmap
         if(mapid(jj).eq.pyid) then
            if(mapok(jj)) oc=trim(mapoc(jj))
            return
         endif
      enddo
    end function ocid
!
    logical function knownid(pyid)
      character*(*) pyid
      integer jj
      knownid=.false.
      do jj=1,nmap
         if(mapid(jj).eq.pyid) then
            knownid=.true.; return
         endif
      enddo
    end function knownid
!
! the element of a single element ion
    function ionel(pyid) result(oc)
      character*(*) pyid
      character(len=:), allocatable :: oc
      integer jj
      oc=' '
      do jj=1,nmap
         if(mapid(jj).eq.pyid) then
            if(mapok(jj)) oc=trim(mapel(jj))
            return
         endif
      enddo
    end function ionel
!
!==========================================================================
    subroutine pyelement(inode)
      integer inode
      character*2 sym
      character(len=:), allocatable :: ref
      double precision mass,h298,s298
      integer jj
      logical sel
      sym=getatt2(inode,'id')
      call capson(sym)
      sel=.false.
      do jj=1,nsel
         if(el(jj).eq.sym) sel=.true.
      enddo
      if(sym.eq.'VA') sel=.true.
      if(nmap.lt.maxmap) then
         nmap=nmap+1
         mapid(nmap)=getatt2(inode,'id'); mapoc(nmap)=sym; mapel(nmap)=sym
         mapok(nmap)=sel
      endif
      if(.not.sel .or. sym.eq.'VA' .or. sym.eq.'/-') return
      ref=getatt2(inode,'reference_phase')
      if(ref.eq.'BLANK' .or. len_trim(ref).eq.0) ref='SER'
      mass=rval(getatt2(inode,'mass'),1.0D0)
      h298=rval(getatt2(inode,'H298'),0.0D0)
      s298=rval(getatt2(inode,'S298'),0.0D0)
      call store_element(sym,' ',ref,mass,h298,s298)
      if(gx%bmperr.ne.0) then
         write(*,*)'3EP error entering element ',sym,gx%bmperr
      endif
    end subroutine pyelement
!
!==========================================================================
    subroutine pyspecies(inode)
! species have nested ChemicalElement tags with refid and ratio
      integer inode
      integer jj,ne
      character(len=:), allocatable :: id,oname
      logical sel
      id=getatt2(inode,'id')
      charge=rval(getatt2(inode,'charge'),0.0D0)
      ne=0; sel=.true.
      jj=child(inode,'ChemicalElement')
      do while(jj.gt.0)
         if(ne.lt.9) then
            ne=ne+1
            els(ne)=getatt2(jj,'refid')
            call capson(els(ne))
            coef(ne)=rval(getatt2(jj,'ratio'),1.0D0)
            if(len_trim(ocid(getatt2(jj,'refid'))).eq.0) sel=.false.
         endif
         jj=nextsame(jj)
      enddo
! OC name: the Id without ".0" after the charge, like MG+2.0 -> MG+2
      oname=id
      call capson(oname)
      jj=len_trim(oname)
      if(jj.gt.2) then
         if(oname(jj-1:jj).eq.'.0') oname=oname(1:jj-2)
      endif
      if(nmap.lt.maxmap) then
         nmap=nmap+1
         mapid(nmap)=id; mapoc(nmap)=oname; mapok(nmap)=sel
         mapel(nmap)=' '
         if(ne.eq.1) mapel(nmap)=els(1)
      endif
      if(.not.sel) return
      if(charge.ne.0.0D0) then
! the electron is /- with stoichiometry -charge
         ne=ne+1
         els(ne)='/-'
         coef(ne)=-charge
      endif
      call enter_species(oname,ne,els,coef)
      if(gx%bmperr.ne.0) then
! an element is also a species, not an error
         gx%bmperr=0
      endif
    end subroutine pyspecies
!
!==========================================================================
    subroutine pyphase(inode)
      integer inode
      integer imod,icarr,isite,icon,jj,ll,ipar
      character(len=:), allocatable :: mtype,pyname,cname
      character*24 phname
      pyname=getatt2(inode,'id')
! OC phase name: upper case, other characters than letters, digits and _
! replaced by _, a final _ removed, like CL2(G) -> CL2_G
      phname=pyname
      call capson(phname)
      do jj=1,len_trim(phname)
         ch1=phname(jj:jj)
         if(.not.((ch1.ge.'A' .and. ch1.le.'Z') .or. &
              (ch1.ge.'0' .and. ch1.le.'9') .or. ch1.eq.'_')) phname(jj:jj)='_'
      enddo
      jj=len_trim(phname)
      do while(jj.gt.1)
         if(phname(jj:jj).ne.'_') exit
         phname(jj:jj)=' '; jj=jj-1
      enddo
      if(phname.ne.pyname) write(*,20)trim(pyname),trim(phname)
20    format('3EP phase ',a,' renamed ',a)
      imod=child(inode,'Model')
      if(imod.eq.0) then
         write(*,*)'3EP no Model for phase ',trim(pyname)
         return
      endif
      mtype=getatt2(imod,'type')
      if(mtype.eq.'MQMQA') then
         call pymqmqa(inode,imod,phname)
         return
      elseif(mtype.ne.'CEF') then
         write(*,21)trim(mtype),trim(pyname)
21       format('3EP model ',a,' not implemented, phase ',a,' ignored')
         return
      endif
!------------------------------------- CEF
      icarr=child(imod,'ConstituentArray')
      nsl=0; nc=0
      isite=child(icarr,'Site')
      do while(isite.gt.0)
         nsl=nsl+1
         if(nsl.gt.maxsubl) then
            write(*,*)'3EP too many sublattices in ',trim(pyname)
            return
         endif
         sitid(nsl)=getatt2(isite,'id')
         sites(nsl)=rval(getatt2(isite,'ratio'),1.0D0)
         knr(nsl)=0
         icon=child(isite,'Constituent')
         do while(icon.gt.0)
            cname=ocid(getatt2(icon,'refid'))
            if(len_trim(cname).gt.0) then
               nc=nc+1; const(nc)=cname; knr(nsl)=knr(nsl)+1
            endif
            icon=nextsame(icon)
         enddo
! a sublattice without selected constituents, the phase cannot exist
         if(knr(nsl).eq.0) return
         isite=nextsame(isite)
      enddo
      if(nsl.eq.0) return
      model='CEF '; phtype=' '; emodel=0; warning=.false.
      call enter_phase(phname,nsl,knr,const,sites,model,phtype,warning,emodel)
      if(gx%bmperr.ne.0) return
      call find_phase_by_name_exact(phname,iph,ics)
      if(gx%bmperr.ne.0) return
      lokph=phases(iph)
! magnetic model
      jj=child(imod,'MagneticOrdering')
      if(jj.gt.0) then
         if(getatt2(jj,'type').eq.'IHJ') then
            if(abs(rval(getatt2(jj,'afm_factor'),-3.0D0)+1.0D0).lt.1.0D-3) then
               call add_addrecord(lokph,'Y',indenmagnetic)
            else
               call add_addrecord(lokph,'N',indenmagnetic)
            endif
         else
            write(*,*)'3EP unknown magnetic model ',getatt2(jj,'type'),&
                 ' for phase ',trim(phname)
         endif
      endif
! parameters
      ipar=child(inode,'Parameter')
      do while(ipar.gt.0)
         call pyparameter(ipar,phname)
         ipar=nextsame(ipar)
      enddo
    end subroutine pyphase
!
!==========================================================================
    subroutine pyparameter(ipar,phname)
! a CEF parameter, type G, TC, BMAGN etc, Order, ConstituentArray, Interval
      integer ipar
      character*(*) phname
      integer icarr,isite,icon,ll,jj,iord
      character(len=:), allocatable :: ptype,carr,sub,cname
      character*24 sid
      ptype=getatt2(ipar,'type')
      call capson(ptype)
      iord=0
      jj=child(ipar,'Order')
      if(jj.gt.0) iord=nint(rval(nd(jj)%text,0.0D0))
! constituent array in the order of the sublattices of the phase
      icarr=child(ipar,'ConstituentArray')
      carr=' '
      do ll=1,nsl
         sub=' '
         isite=child(icarr,'Site')
         do while(isite.gt.0)
            sid=getatt2(isite,'refid')
            if(sid.eq.sitid(ll)) then
               icon=child(isite,'Constituent')
               do while(icon.gt.0)
                  cname=ocid(getatt2(icon,'refid'))
                  if(len_trim(cname).eq.0) then
                     if(.not.knownid(getatt2(icon,'refid'))) write(*,30)&
                          getatt2(icon,'refid'),trim(ptype),trim(phname)
30                   format('3EP unknown constituent ',a,' in a ',a,&
                          ' parameter of ',a,', ignored')
! constituent not selected, ignore parameter
                     return
                  endif
                  if(len_trim(sub).gt.0) then
                     sub=trim(sub)//','//cname
                  else
                     sub=cname
                  endif
                  icon=nextsame(icon)
               enddo
            endif
            isite=nextsame(isite)
         enddo
         if(len_trim(sub).eq.0) sub='*'
         if(ll.eq.1) then
            carr=trim(sub)
         else
            carr=trim(carr)//':'//trim(sub)
         endif
      enddo
      pid=trim(ptype)//'('//trim(phname)//','//trim(carr)//';'//&
           char(iord+ichar('0'))//')'
      call intervals(ipar,expr)
      if(len_trim(expr).eq.0) return
      call xtdb_enter_parameter(pid,expr,'PYCALPHAD')
    end subroutine pyparameter
!
!==========================================================================
    subroutine intervals(ipar,res)
! the Interval tags as a TDB expression "lowT expr; highT Y expr; highT N"
! or a constant value in the text of the Parameter tag
      integer ipar
      character(len=:), allocatable :: res
      integer jj,nr2
      character(len=:), allocatable :: lo,hi,ex
      res=' '
      nr2=0
      jj=child(ipar,'Interval')
      do while(jj.gt.0)
         lo=getatt2(jj,'lower'); hi=getatt2(jj,'upper')
         if(len_trim(lo).eq.0) lo='298.15'
         if(len_trim(hi).eq.0) hi='6000'
         ex=pyexpr(nd(jj)%text)
         if(nr2.eq.0) then
            res=trim(lo)//' '//ex//'; '//trim(hi)
         else
            res=trim(res)//' Y '//ex//'; '//trim(hi)
         endif
         nr2=nr2+1
         jj=nextsame(jj)
      enddo
      if(nr2.gt.0) then
         res=trim(res)//' N'
      elseif(len_trim(nd(ipar)%text).gt.0) then
! a constant
         res='298.15 '//pyexpr(nd(ipar)%text)//'; 6000 N'
      endif
    end subroutine intervals
!
!==========================================================================
    function pyexpr(pytext) result(oc)
! translate a PyCalphad expression to OC TP function syntax:
! spaces removed, upper case, T**2.0 -> T**2, T**(-1.0) -> T**(-1),
! T**0.5 -> TPOWnn, a helper function EXP(0.5*LN(T))
      character*(*) pytext
      character(len=:), allocatable :: oc,rest,num
      character*12 cnum
      integer ia,ib,jj,ipw
      double precision pw
      logical paren
      oc=' '
      do jj=1,len_trim(pytext)
         if(pytext(jj:jj).ne.' ') oc=oc//pytext(jj:jj)
      enddo
      oc=trim(adjustl(oc))
      if(len_trim(oc).eq.0) then
         oc='0'; return
      endif
      call capson(oc)
      ia=1
      do while(.true.)
         jj=index(oc(ia:),'T**')
         if(jj.le.0) exit
         ia=ia+jj-1
         ib=ia+3
         paren=oc(ib:ib).eq.'('
         if(paren) then
            jj=index(oc(ib:),')')
            num=oc(ib+1:ib+jj-2)
            ib=ib+jj
         else
            jj=ib
            do while(jj.le.len_trim(oc))
               ch1=oc(jj:jj)
               if(.not.((ch1.ge.'0'.and.ch1.le.'9').or.ch1.eq.'.')) exit
               jj=jj+1
            enddo
            num=oc(ib:jj-1)
            ib=jj
         endif
         pw=rval(num,1.0D0)
         rest=oc(ib:)
         if(abs(pw-nint(pw)).lt.1.0D-10) then
            ipw=nint(pw)
            write(cnum,'(i0)')ipw
            if(ipw.ge.0) then
               oc=oc(1:ia-1)//'T**'//trim(cnum)
            else
               oc=oc(1:ia-1)//'T**('//trim(cnum)//')'
            endif
         else
            oc=oc(1:ia-1)//powfun(pw)
         endif
         ia=len(oc)+1
         oc=oc//rest
      enddo
    end function pyexpr
!
!==========================================================================
    function powfun(pw) result(fname)
! helper TP functions for T**pw with pw not an integer, as in TDB files
! from the FactSage converter: LNT=LN(T), TPHnn=pw*LNT, TPOWnn=EXP(TPHnn)
      double precision pw
      character(len=:), allocatable :: fname
      character*8 nr
      character*24 fh
      integer jj
      do jj=1,npow
         if(abs(powval(jj)-pw).lt.1.0D-10) goto 100
      enddo
      if(.not.lnt) then
         call xtdb_store_tpfun('PYLNT','0.01 LN(T); 20000 N')
         lnt=.true.
      endif
      if(npow.ge.maxpow) then
         write(*,*)'3EP too many non-integer powers of T'
         jj=npow; goto 100
      endif
      npow=npow+1; powval(npow)=pw; jj=npow
      write(nr,'(i2.2)')jj
      write(fh,'(G16.8)')pw
      call xtdb_store_tpfun('PYTPH'//trim(nr),'0.01 '//trim(adjustl(fh))//&
           '*PYLNT; 20000 N')
      call xtdb_store_tpfun('PYTPOW'//trim(nr),'0.01 EXP(PYTPH'//trim(nr)//&
           '); 20000 N')
100   continue
      write(nr,'(i2.2)')jj
      fname='PYTPOW'//trim(nr)
    end function powfun
!
!==========================================================================
    subroutine pymqmqa(inode,imod,phname)
! The MQMQA phase.  The quads are created from the MQMZ parameters with the
! coordination numbers, the pairs need also Zeta and StoichiometricFactors
! from the MQMG parameter which has the Gibbs energy of the pure salt.
      integer inode,imod
      character*24 phname
      integer ipar,icarr,isite,icon,jj,ll,iq,s,ipair
      character(len=:), allocatable :: ptype,qtext,ion,fname
      character*24 cc(2),aa(2),anames(10),cnames(10)
      integer nc2,na2,kk,ngrp,igrp(20),icat
      double precision zeta,sf(5),factor
      character*16 num
      if(mqmqadone) then
         write(*,40)trim(phname)
40       format('3EP only one MQMQA phase allowed, ',a,' ignored'/&
              '    (OC creates composition sets when needed)')
         return
      endif
!---------------------------- collect quads from MQMZ
      nq=0
      ipar=child(inode,'Parameter')
      do while(ipar.gt.0)
         if(getatt2(ipar,'type').eq.'MQMZ') then
            call quadions(ipar,cc,nc2,aa,na2,skip)
            if(.not.skip .and. nq.lt.maxq) then
               nq=nq+1
               ncat(nq)=nc2; nan(nq)=na2
               qcat(:,nq)=cc; qan(:,nq)=aa
               qz(:,nq)=0.0D0
               jj=child(ipar,'Coordinations')
               if(jj.gt.0) read(nd(jj)%text,*,iostat=ios)(qz(kk,nq),kk=1,4)
               qname(nq)=trim(cc(1))//trim(cc(2))//'/'//trim(aa(1))//trim(aa(2))
            endif
         endif
         ipar=nextsame(ipar)
      enddo
      if(nq.eq.0) then
         write(*,*)'3EP no quads selected for MQMQA phase ',trim(phname)
         return
      endif
!---------------------------- enter the quads, pairs first
      do s=1,2
         do iq=1,nq
            if(s.eq.1 .and. .not.(ncat(iq).eq.1 .and. nan(iq).eq.1)) cycle
            if(s.eq.2 .and. (ncat(iq).eq.1 .and. nan(iq).eq.1)) cycle
            if(ncat(iq).eq.1 .and. nan(iq).eq.1) then
! a pair needs zeta and the stoichiometric factors of the salt
               call pairdata(inode,qcat(1,iq),qan(1,iq),zeta,sf,ipair)
               qtext=trim(qcat(1,iq))//'/'//trim(qan(1,iq))//' '//&
                    rtext(qz(1,iq))//' '//rtext(qz(3,iq))//' '//rtext(zeta)//&
                    ' '//rtext(sf(1))//' '//rtext(sf(2))
            elseif(ncat(iq).eq.2 .and. nan(iq).eq.1) then
               qtext=trim(qcat(1,iq))//','//trim(qcat(2,iq))//'/'//&
                    trim(qan(1,iq))//' '//rtext(qz(1,iq))//' '//&
                    rtext(qz(2,iq))//' '//rtext(qz(3,iq))
            elseif(ncat(iq).eq.1 .and. nan(iq).eq.2) then
               qtext=trim(qcat(1,iq))//'/'//trim(qan(1,iq))//','//&
                    trim(qan(2,iq))//' '//rtext(qz(1,iq))//' '//&
                    rtext(qz(3,iq))//' '//rtext(qz(4,iq))
            else
               qtext=trim(qcat(1,iq))//','//trim(qcat(2,iq))//'/'//&
                    trim(qan(1,iq))//','//trim(qan(2,iq))//' '//&
                    rtext(qz(1,iq))//' '//rtext(qz(2,iq))//' '//&
                    rtext(qz(3,iq))//' '//rtext(qz(4,iq))
            endif
            name1=qname(iq)
            call mqmqa_species(name1,qtext//' :',nend)
            if(gx%bmperr.ne.0) then
               write(*,*)'3EP error entering quad ',trim(qtext),gx%bmperr
               gx%bmperr=0
            endif
         enddo
      enddo
!---------------------------- the phase
      do iq=1,nq
         const(iq)=trim(qname(iq))//'-Q'
      enddo
      knr(1)=nq
      sites(1)=1.0D0
      model='MQMQX '; phtype='X'; emodel=0; warning=.false.
      call enter_phase(phname,1,knr,const,sites,model,phtype,warning,emodel)
      if(gx%bmperr.ne.0) then
         write(*,*)'3EP error entering MQMQA phase ',trim(phname),gx%bmperr
         return
      endif
      mqmqadone=.true.
!---------------------------- excess parameters MQMX
      ipar=child(inode,'Parameter')
      do while(ipar.gt.0)
         if(getatt2(ipar,'type').eq.'MQMX') call pymqmx(ipar,phname)
         ipar=nextsame(ipar)
      enddo
!---------------------------- Gibbs energies of the quads
      do iq=1,nq
         if(ncat(iq).eq.1 .and. nan(iq).eq.1) then
            call pairdata(inode,qcat(1,iq),qan(1,iq),zeta,sf,ipair)
            if(ipair.le.0) then
               write(*,*)'3EP no MQMG parameter for pair ',trim(qname(iq))
               cycle
            endif
! the Gibbs energy of the salt in a TP function, the quad has 2/Z_A atoms
! of the cation and the salt sf(1)
            fname='PYG'//trim(qcat(1,iq))//trim(qan(1,iq))
            call intervals(ipair,expr)
            call xtdb_store_tpfun(fname,expr)
            factor=2.0D0/(qz(1,iq)*sf(1))
            write(num,'(F14.10)')factor
            expr='0.01 '//trim(adjustl(num))//'*'//fname//'; 20000 N'
         else
! the other quads need a G parameter, zero if not set from an MQMX
            if(qhasg(iq)) cycle
            expr='0.01 0; 20000 N'
         endif
         pid='G('//trim(phname)//','//trim(qname(iq))//'-Q;0)'
         call xtdb_enter_parameter(pid,expr,'PYCALPHAD')
      enddo
!---------------------------- chemical groups for the ternary asymmetries
      jj=child(imod,'ChemicalGroups')
      if(jj.gt.0) call pygroups(jj,phname)
    end subroutine pymqmqa
!
!--------------------------------------------------------------------------
    subroutine quadions(ipar,cc,nc2,aa,na2,skp)
! the distinct cations and anions (as OC element names) of a quad parameter
      integer ipar,nc2,na2
      character*24 cc(2),aa(2)
      logical skp
      integer icarr,isite,icon,ll
      character(len=:), allocatable :: e
      cc=' '; aa=' '; nc2=0; na2=0; skp=.false.
      icarr=child(ipar,'ConstituentArray')
      isite=child(icarr,'Site')
      ll=0
      do while(isite.gt.0)
         ll=ll+1
         icon=child(isite,'Constituent')
         do while(icon.gt.0)
            e=ionel(getatt2(icon,'refid'))
            if(len_trim(e).eq.0) then
               skp=.true.; return
            endif
            if(ll.eq.1) then
               if(nc2.eq.0) then
                  nc2=1; cc(1)=e
               elseif(e.ne.cc(1) .and. nc2.eq.1) then
                  nc2=2; cc(2)=e
               endif
            else
               if(na2.eq.0) then
                  na2=1; aa(1)=e
               elseif(e.ne.aa(1) .and. na2.eq.1) then
                  na2=2; aa(2)=e
               endif
            endif
            icon=nextsame(icon)
         enddo
         isite=nextsame(isite)
      enddo
      if(nc2.eq.0 .or. na2.eq.0) skp=.true.
    end subroutine quadions
!
!--------------------------------------------------------------------------
    subroutine pairdata(inode,cat,an,zeta,sf,ipair)
! find the MQMG parameter for the pair cat/an
      integer inode,ipar,ipair
      character*24 cat,an,cc(2),aa(2)
      double precision zeta,sf(5)
      integer nc2,na2,jj,kk
      logical skp
      ipair=0; zeta=2.4D0; sf=1.0D0
      ipar=child(inode,'Parameter')
      do while(ipar.gt.0)
         if(getatt2(ipar,'type').eq.'MQMG') then
            call quadions(ipar,cc,nc2,aa,na2,skp)
            if(.not.skp .and. cc(1).eq.cat .and. aa(1).eq.an) then
               ipair=ipar
               jj=child(ipar,'Zeta')
               if(jj.gt.0) zeta=rval(nd(jj)%text,2.4D0)
               jj=child(ipar,'StoichiometricFactors')
               if(jj.gt.0) read(nd(jj)%text,*,iostat=ios)(sf(kk),kk=1,5)
               return
            endif
         endif
         ipar=nextsame(ipar)
      enddo
    end subroutine pairdata
!
!--------------------------------------------------------------------------
    subroutine pymqmx(ipar,phname)
! MQMQA excess parameter.  Only binary systems with one anion
! G(phase,AB/X-Q,A/X-Q,B/X-Q;G,p,q) or one cation G(phase,A/XY-Q,...)
! Checked against Thermochimica with the same DAT file 2026.11.28
      integer ipar
      character*24 phname
      character*24 cc(2),aa(2)
      integer nc2,na2,jj,kk,ex(4)
      logical skp
      character(len=:), allocatable :: code,fname
      character*24 q1,q2,qm,qs
      character*2 nr
      integer e1,e2,im
      call quadions(ipar,cc,nc2,aa,na2,skp)
      if(skp) return
      code='G'
      jj=child(ipar,'MixingCode')
      if(jj.gt.0) code=getatt2(jj,'type')
      call capson(code)
      ex=0
      jj=child(ipar,'Exponents')
      if(jj.gt.0) read(nd(jj)%text,*,iostat=ios)(ex(kk),kk=1,4)
! The DAT/PyCalphad excess terms are for the reaction AA/X+BB/X=2AB/X and
! OC needs half of them (as in TDB files from the FactSage converter).
! The term with all exponents zero is added to G of the mixed quad, the
! others are excess parameters where the exponents are given in the
! alphabetical order of the two pairs (the order of the constituents).
      call intervals(ipar,expr)
      if(len_trim(expr).eq.0) return
      if(nc2.eq.2 .and. na2.eq.1) then
         q1=trim(cc(1))//'/'//trim(aa(1)); q2=trim(cc(2))//'/'//trim(aa(1))
         qm=findquad(cc(1),cc(2),aa(1),' ')
         e1=ex(1); e2=ex(2)
      elseif(nc2.eq.1 .and. na2.eq.2) then
         q1=trim(cc(1))//'/'//trim(aa(1)); q2=trim(cc(1))//'/'//trim(aa(2))
         qm=findquad(cc(1),' ',aa(1),aa(2))
         e1=ex(3); e2=ex(4)
      else
         write(*,*)'3EP MQMQA excess parameter not implemented: ',&
              trim(cc(1)),' ',trim(cc(2)),' / ',trim(aa(1)),' ',trim(aa(2))
         return
      endif
      im=lastq
      if(q2.lt.q1) then
         qs=q1; q1=q2; q2=qs
         kk=e1; e1=e2; e2=kk
      endif
      write(nr,'(2i1)')e1,e2
      fname='PYX'//trim(cc(1))//trim(cc(2))//trim(aa(1))//trim(aa(2))//nr
      call xtdb_store_tpfun(fname,expr)
      if(e1.eq.0 .and. e2.eq.0) then
         pid='G('//trim(phname)//','//trim(qm)//'-Q;0)'
         if(im.gt.0) qhasg(im)=.true.
      else
         pid='G('//trim(phname)//','//trim(qm)//'-Q,'//trim(q1)//'-Q,'//&
              trim(q2)//'-Q;'//code(1:1)//','//char(e1+ichar('0'))//','//&
              char(e2+ichar('0'))//')'
      endif
      call xtdb_enter_parameter(pid,'0.01 0.5*'//fname//'; 20000 N',&
           'PYCALPHAD')
    end subroutine pymqmx
!
!--------------------------------------------------------------------------
    function findquad(c1,c2,a1,a2) result(qn)
! the name of the quad with cations c1,c2 and anions a1,a2 in any order
      character*(*) c1,c2,a1,a2
      character(len=:), allocatable :: qn
      integer iq
      logical cok,aok
      qn=trim(c1)//trim(c2)//'/'//trim(a1)//trim(a2)
      lastq=0
      do iq=1,nq
         cok=(qcat(1,iq).eq.c1 .and. qcat(2,iq).eq.c2) .or. &
              (qcat(1,iq).eq.c2 .and. qcat(2,iq).eq.c1)
         aok=(qan(1,iq).eq.a1 .and. qan(2,iq).eq.a2) .or. &
              (qan(1,iq).eq.a2 .and. qan(2,iq).eq.a1)
         if(cok .and. aok) then
            qn=trim(qname(iq)); lastq=iq; return
         endif
      enddo
    end function findquad
!
!--------------------------------------------------------------------------
    subroutine pygroups(igr,phname)
! ChemicalGroups with Cations and Anions with groupid, as TDB GROUPS
      integer igr
      character*24 phname
      integer ic,jj,g,gmax,ncg
      character(len=:), allocatable :: grp,e
      grp=' '
      ncg=0
      do ic=1,2
         if(ic.eq.1) jj=child(igr,'Cations')
         if(ic.eq.2) then
            jj=child(igr,'Anions')
            grp=trim(grp)//' /'
         endif
         if(jj.eq.0) cycle
         gmax=0
         call maxgroup(jj,gmax)
         do g=1,gmax
            call groupmembers(jj,g,e)
            if(len_trim(e).gt.0) then
               grp=trim(grp)//' '//trim(e)//' ;'
               if(ic.eq.1) ncg=ncg+1
            endif
         enddo
      enddo
! with only 2 cation groups there is no ternary
      if(ncg.lt.2) return
      call set_ternary_asymmetry_tdb(trim(phname)//' GROUPS '//trim(grp))
      if(gx%bmperr.ne.0) then
         write(*,*)'3EP error setting ternary groups ',gx%bmperr
         gx%bmperr=0
      endif
    end subroutine pygroups
!
    subroutine maxgroup(jj,gmax)
      integer jj,gmax,icon
      icon=child(jj,'Constituent')
      do while(icon.gt.0)
         gmax=max(gmax,nint(rval(getatt2(icon,'groupid'),0.0D0)))
         icon=nextsame(icon)
      enddo
    end subroutine maxgroup
!
    subroutine groupmembers(jj,g,e)
      integer jj,g,icon
      character(len=:), allocatable :: e,x
      e=' '
      icon=child(jj,'Constituent')
      do while(icon.gt.0)
         if(nint(rval(getatt2(icon,'groupid'),0.0D0)).eq.g) then
            x=ionel(getatt2(icon,'refid'))
            if(len_trim(x).gt.0) e=trim(e)//' '//x
         endif
         icon=nextsame(icon)
      enddo
    end subroutine groupmembers
!
    function rtext(x) result(t)
      double precision x
      character(len=:), allocatable :: t
      character*24 w
      write(w,'(G16.8)')x
      t=trim(adjustl(w))
! remove trailing zeros after a decimal point
      if(index(t,'.').gt.0 .and. index(t,'E').eq.0) then
         do while(t(len(t):len(t)).eq.'0')
            t=t(1:len(t)-1)
         enddo
         if(t(len(t):len(t)).eq.'.') t=t(1:len(t)-1)
      endif
    end function rtext
!
  end subroutine pycalphad_read
