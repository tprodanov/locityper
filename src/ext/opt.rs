

/// Compile time zero-sized structure, used as a more readable alternative to const bool generic.
pub trait Flag : Copy + Default {
    fn enabled(self) -> bool;
}

#[derive(Clone, Copy, Default)]
pub struct Off;

impl Flag for Off {
    #[inline(always)]
    fn enabled(self) -> bool { false }
}

#[derive(Clone, Copy, Default)]
pub struct On;

impl Flag for On {
    #[inline(always)]
    fn enabled(self) -> bool { true }
}

/// Compile-time option.
pub trait Optional<T> {
    type Flag : Flag;

    #[inline(always)]
    fn flag(&self) -> Self::Flag {
        Self::Flag::default()
    }

    #[inline(always)]
    fn enabled(&self) -> bool {
        self.flag().enabled()
    }

    fn get(self) -> Option<T>;

    fn get_ref(&self) -> Option<&T>;

    fn get_mut(&mut self) -> Option<&mut T>;
}

#[derive(Clone, Copy, Default)]
pub struct Without;

impl<T> Optional<T> for Without {
    type Flag = Off;

    #[inline(always)]
    fn get(self) -> Option<T> { None }

    #[inline(always)]
    fn get_ref(&self) -> Option<&T> { None }

    #[inline(always)]
    fn get_mut(&mut self) -> Option<&mut T> { None }
}

#[derive(Clone, Copy)]
pub struct With<T>(pub T);

impl<T> Optional<T> for With<T> {
    type Flag = On;

    #[inline(always)]
    fn get(self) -> Option<T> { Some(self.0) }

    #[inline(always)]
    fn get_ref(&self) -> Option<&T> { Some(&self.0) }

    #[inline(always)]
    fn get_mut(&mut self) -> Option<&mut T> { Some(&mut self.0) }
}

/// Allows to reborrow mutable reference, wrapped in `With`.
pub trait ReborrowOpt<T: ?Sized> {
    type Borrow<'a>: Optional<&'a mut T> where Self: 'a, T: 'a;

    /// Temporarily borrows mutable reference.
    fn reborrow(&mut self) -> Self::Borrow<'_>;
}

impl<'b, T: ?Sized> ReborrowOpt<T> for With<&'b mut T> {
    type Borrow<'a> = With<&'a mut T> where Self: 'a, T: 'a;

    #[inline(always)]
    fn reborrow(&mut self) -> With<&mut T> {
        With(&mut *self.0)
    }
}

impl<T: ?Sized> ReborrowOpt<T> for Without {
    type Borrow<'a> = Without where Self: 'a, T: 'a;

    #[inline(always)]
    fn reborrow(&mut self) -> Without { Without }
}
