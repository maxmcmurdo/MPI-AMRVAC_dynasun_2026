module mod_whiski
  use mod_whiski_phys
  use mod_amrvac

  implicit none
  public

contains

  subroutine whiski_activate()
    call whiski_phys_init()
  end subroutine whiski_activate

end module mod_whiski
