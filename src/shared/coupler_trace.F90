!> @file coupler_trace.F90
!! @brief Regiões de tempo do acoplador no perfil do ESMF.
!!
!! Cada par trace_enter/trace_exit delimita uma região com nome. Com
!! ESMF_RUNTIME_PROFILE=ON, o ESMF mede o tempo de cada região e a grava no
!! ESMF_Profile.summary, aninhada na fase do componente que a chamou (por
!! exemplo, '[MED] RunPhase1' > 'MED:compute_fluxes'). Sem o perfil ligado, o
!! ESMF ignora as regiões, e o custo é o de uma chamada vazia.
!!
!! As regiões só medem tempo: não tocam em campos nem em comunicação, e os
!! resultados da rodada não mudam.
!!
!! Regras de uso:
!!   - toda trace_enter tem a sua trace_exit, com o mesmo nome, antes de
!!     qualquer return da rotina que a abriu;
!!   - nomes no formato '<marca>:<etapa>' (marca COMP_* de coupler_log), sem
!!     espaços e sem acentos, para que o perfil seja lido por
!!     tools/benchmark/custo-base/extrai_custo_base.py.
!!
!! Uma falha do ESMF ao abrir ou fechar a região vira aviso: a medida de
!! tempo nunca para a rodada.
!!
!! Exemplo:
!!   call trace_enter('MED:compute_fluxes')
!!   call compute_fluxes(...)
!!   call trace_exit('MED:compute_fluxes')
!!
!! INPE / CGCT / DIMNT, GT Acoplamento de Modelos.
module coupler_trace_mod

  use ESMF,            only : ESMF_TraceRegionEnter, ESMF_TraceRegionExit, ESMF_SUCCESS
  use coupler_log_mod, only : COMP_DRV, log_warning

  implicit none
  private

  public :: trace_enter, trace_exit

contains

  !> @brief Abre a região de tempo region.
  !! @param[in] region  nome da região ('<marca>:<etapa>')
  subroutine trace_enter(region)
    character(len=*), intent(in) :: region

    integer :: rc

    call ESMF_TraceRegionEnter(trim(region), rc=rc)
    if (rc /= ESMF_SUCCESS) &
      call log_warning(COMP_DRV, 'regiao de tempo nao aberta: '//trim(region))
  end subroutine trace_enter

  !> @brief Fecha a região de tempo region, aberta por trace_enter.
  !! @param[in] region  nome da região, igual ao de trace_enter
  subroutine trace_exit(region)
    character(len=*), intent(in) :: region

    integer :: rc

    call ESMF_TraceRegionExit(trim(region), rc=rc)
    if (rc /= ESMF_SUCCESS) &
      call log_warning(COMP_DRV, 'regiao de tempo nao fechada: '//trim(region))
  end subroutine trace_exit

end module coupler_trace_mod
